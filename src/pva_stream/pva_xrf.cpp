/***
Copyright (c) 2016, UChicago Argonne, LLC. All rights reserved.

Copyright 2016. UChicago Argonne, LLC. This software was produced
under U.S. Government contract DE-AC02-06CH11357 for Argonne National
Laboratory (ANL), which is operated by UChicago Argonne, LLC for the
U.S. Department of Energy. The U.S. Government has rights to use,
reproduce, and distribute this software.  NEITHER THE GOVERNMENT NOR
UChicago Argonne, LLC MAKES ANY WARRANTY, EXPRESS OR IMPLIED, OR
ASSUMES ANY LIABILITY FOR THE USE OF THIS SOFTWARE.  If software is
modified to produce derivative works, such modified software should
be clearly marked, so as not to confuse it with the version available
from ANL.

Additionally, redistribution and use in source and binary forms, with
or without modification, are permitted provided that the following
conditions are met:

    * Redistributions of source code must retain the above copyright
      notice, this list of conditions and the following disclaimer.

    * Redistributions in binary form must reproduce the above copyright
      notice, this list of conditions and the following disclaimer in
      the documentation and/or other materials provided with the
      distribution.

    * Neither the name of UChicago Argonne, LLC, Argonne National
      Laboratory, ANL, the U.S. Government, nor the names of its
      contributors may be used to endorse or promote products derived
      from this software without specific prior written permission.

THIS SOFTWARE IS PROVIDED BY UChicago Argonne, LLC AND CONTRIBUTORS
"AS IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT
LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS
FOR A PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL UChicago
Argonne, LLC OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT,
INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING,
BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES;
LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER
CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT
LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN
ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE
POSSIBILITY OF SUCH DAMAGE.
***/

/// C++ port of bin/pva_xrf.py: monitor an EPICS pvAccess NTNDArray image
/// channel, sum each detector frame into a 1-D spectrum, fit it with NNLS + ROI
/// routines, and stream the resulting element counts over ZeroMQ.

#include <atomic>
#include <condition_variable>
#include <csignal>
#include <cstdlib>
#include <deque>
#include <fstream>
#include <iostream>
#include <memory>
#include <mutex>
#include <string>
#include <thread>
#include <unordered_map>
#include <vector>

#include <json/json.h>

// EPICS pvAccess / pvData / normativeTypes / pvaClient
#include <pv/pvData.h>
#include <pv/pvaClient.h>
#include <pv/ntndarray.h>

// EPICS Channel Access (for the classic_config scalar PVs)
#include <cadef.h>

// XRF-Maps library
#include "core/defines.h"
#include "data_struct/spectra.h"
#include "data_struct/stream_block.h"
#include "data_struct/fit_parameters.h"
#include "data_struct/params_override.h"
#include "fitting/models/gaussian_model.h"
#include "fitting/routines/nnls_fit_routine.h"
#include "fitting/routines/roi_fit_routine.h"
#include "io/file/hl_file_io.h"
#include "workflow/xrf/spectra_net_streamer.h"

using namespace epics::pvData;
using namespace epics::pvaClient;
using epics::nt::NTNDArray;
using epics::nt::NTNDArrayPtr;

//-----------------------------------------------------------------------------

static std::string element_csv_filename = "../reference/xrf_library.csv";
static std::string element_henke_filename = "../reference/henke.xdr";

// Set by the SIGINT handler; the main loop and worker watch it to shut down.
static std::atomic<bool> g_stop(false);

static void sigint_handler(int) { g_stop.store(true); }

//-----------------------------------------------------------------------------

/// Everything parsed out of the config json. Mirrors the dict used in main().
struct Config
{
    std::string pva_channel;
    std::string pva_interferometer;   // empty => no interferometer
    std::string node_name;
    std::string pv_host_ip;
    int pva_queue_size = 256;

    bool has_classic = false;
    std::string curr_row_pv;
    std::string height_pv;
    std::string width_pv;

    bool has_param_override = false;
    std::string dataset_dir;
    int detector_num = -1;
};

//-----------------------------------------------------------------------------

/// The fields pulled off one NTNDArray update, extracted on the monitor side so
/// the fitting thread never touches an EPICS structure. A null spectra means the
/// update was unusable (wrong rank / unknown type) and should be dropped.
struct Work_Item
{
    int unique_id = -1;
    bool has_unique_id = false;

    data_struct::Spectra<float> spec;   // summed over detectors
    bool valid = false;

    // Attribute-derived scan position / normalization (defaults match python).
    bool has_row = false;      size_t row = 0;
    bool has_col = false;      size_t col = 0;
    bool has_width = false;    size_t width = 0;
    bool has_height = false;   size_t height = 0;
    bool has_array_counter = false; long array_counter = 0;
    float elt = 1.0f;
};

//-----------------------------------------------------------------------------

/// Thread-safe queue of work items, with a stop signal, matching the python
/// queue.Queue + stop_event pattern.
class Work_Queue
{
public:
    void push(std::shared_ptr<Work_Item> item)
    {
        {
            std::lock_guard<std::mutex> lock(_mutex);
            _queue.push_back(std::move(item));
        }
        _cv.notify_one();
    }

    /// Blocks until an item is available or stop() is called. Returns nullptr on stop.
    std::shared_ptr<Work_Item> pop()
    {
        std::unique_lock<std::mutex> lock(_mutex);
        _cv.wait(lock, [this] { return _stop || !_queue.empty(); });
        if (_queue.empty())
        {
            return nullptr;
        }
        auto item = std::move(_queue.front());
        _queue.pop_front();
        return item;
    }

    void stop()
    {
        {
            std::lock_guard<std::mutex> lock(_mutex);
            _stop = true;
        }
        _cv.notify_all();
    }

private:
    std::mutex _mutex;
    std::condition_variable _cv;
    std::deque<std::shared_ptr<Work_Item>> _queue;
    bool _stop = false;
};

//-----------------------------------------------------------------------------

/// Pull a scalar out of an NTNDArray attribute PVUnion as a double, whatever the
/// stored numeric type. Returns false if the value is absent/non-scalar.
static bool attribute_value_as_double(const PVUnionPtr& value_union, double& out)
{
    if (value_union == nullptr)
    {
        return false;
    }
    PVFieldPtr inner = value_union->get();
    if (inner == nullptr)
    {
        return false;
    }
    PVScalarPtr scalar = std::dynamic_pointer_cast<PVScalar>(inner);
    if (scalar == nullptr)
    {
        return false;
    }
    try
    {
        out = scalar->getAs<double>();
        return true;
    }
    catch (const std::exception&)
    {
        return false;
    }
}

//-----------------------------------------------------------------------------

/// Copy the active variant of the NTNDArray `value` union into a float vector.
/// Mirrors the shortValue/ushortValue/intValue/uintValue/floatValue branches in
/// the python. Returns false for an unset union or an unsupported type.
static bool copy_value_union_to_float(const PVUnionPtr& value_union, std::vector<float>& out)
{
    if (value_union == nullptr)
    {
        return false;
    }
    PVFieldPtr stored = value_union->get();
    if (stored == nullptr)
    {
        return false;
    }
    PVScalarArrayPtr arr = std::dynamic_pointer_cast<PVScalarArray>(stored);
    if (arr == nullptr)
    {
        return false;
    }

    const size_t len = arr->getLength();
    out.resize(len);

    // getAs<double> on the whole array handles the type conversion for every
    // numeric element type (short/ushort/int/uint/float/...).
    shared_vector<const double> tmp;
    arr->getAs<double>(tmp);
    if (tmp.size() != len)
    {
        return false;
    }
    for (size_t i = 0; i < len; ++i)
    {
        out[i] = static_cast<float>(tmp[i]);
    }
    return true;
}

//-----------------------------------------------------------------------------

/// Build a Work_Item from one NTNDArray update. Does all parsing/summing here so
/// the monitor callback stays cheap (python's fit_spec, lines 136-190).
static std::shared_ptr<Work_Item> parse_ntndarray(const PVStructurePtr& pv)
{
    auto item = std::make_shared<Work_Item>();

    NTNDArrayPtr ntnd = NTNDArray::wrap(pv);
    if (ntnd == nullptr)
    {
        return item;   // invalid.valid == false
    }

    // uniqueId
    PVIntPtr uid = ntnd->getUniqueId();
    if (uid != nullptr)
    {
        item->unique_id = uid->get();
        item->has_unique_id = true;
    }

    // attributes
    PVStructureArrayPtr attrs = ntnd->getAttribute();
    if (attrs != nullptr)
    {
        PVStructureArray::const_svector attr_vec = attrs->view();
        for (const auto& attr : attr_vec)
        {
            if (attr == nullptr)
            {
                continue;
            }
            PVStringPtr name_field = attr->getSubField<PVString>("name");
            if (name_field == nullptr)
            {
                continue;
            }
            const std::string name = name_field->get();
            PVUnionPtr val = attr->getSubField<PVUnion>("value");
            double dval = 0.0;
            if (false == attribute_value_as_double(val, dval))
            {
                continue;
            }

            if (name == "CurrentRow")
            {
                item->row = static_cast<size_t>(dval);
                item->has_row = true;
            }
            else if (name == "CurrentColumn")
            {
                item->col = static_cast<size_t>(dval);
                item->has_col = true;
            }
            else if (name == "MaxColumn")
            {
                item->width = static_cast<size_t>(dval);
                item->has_width = true;
            }
            else if (name == "MaxRow")
            {
                item->height = static_cast<size_t>(dval);
                item->has_height = true;
            }
            else if (name == "CHAN1SCA0")
            {
                float elt = static_cast<float>(dval / 80000000.0);
                if (elt <= 0.0f)
                {
                    elt = 1.0f;
                }
                item->elt = elt;
            }
            else if (name == "ArrayCounter")
            {
                item->array_counter = static_cast<long>(dval);
                item->has_array_counter = true;
            }
        }
    }

    // dimensions: require rank 2 (spec_size x num_detectors)
    PVStructureArrayPtr dims = ntnd->getDimension();
    if (dims == nullptr || dims->getLength() != 2)
    {
        return item;   // invalid
    }
    PVStructureArray::const_svector dim_vec = dims->view();
    PVIntPtr size0 = dim_vec[0]->getSubField<PVInt>("size");
    PVIntPtr size1 = dim_vec[1]->getSubField<PVInt>("size");
    if (size0 == nullptr || size1 == nullptr)
    {
        return item;   // invalid
    }
    const size_t spec_size = static_cast<size_t>(size0->get());
    const size_t num_detectors = static_cast<size_t>(size1->get());
    if (spec_size == 0 || num_detectors == 0)
    {
        return item;
    }

    // value array
    std::vector<float> flat;
    if (false == copy_value_union_to_float(ntnd->getValue(), flat))
    {
        return item;   // unknown type / unset
    }
    if (flat.size() < spec_size * num_detectors)
    {
        return item;
    }

    // data_arr.reshape(spec_size, num_detectors).sum(axis=1)
    // Row-major: element (s, d) is at flat[s * num_detectors + d].
    item->spec = data_struct::Spectra<float>(spec_size);
    item->spec.setZero();
    for (size_t s = 0; s < spec_size; ++s)
    {
        float acc = 0.0f;
        const size_t base = s * num_detectors;
        for (size_t d = 0; d < num_detectors; ++d)
        {
            acc += flat[base + d];
        }
        item->spec(s) = acc;
    }

    item->valid = item->has_unique_id;   // python requires uniqueId
    return item;
}

//-----------------------------------------------------------------------------

/// The core fit+stream loop state, moved off the main thread. Holds the
/// routines, model and streamer, and tracks scan geometry across frames.
class XRF_Stream_Source
{
public:
    XRF_Stream_Source(const Config& config, data_struct::Params_Override<float>& po)
        : _config(config), _po(po)
    {
        _dataset_directory = "/";
        _dataset_name = "Stream";

        if (config.has_classic)
        {
            // Initial geometry is read over CA before monitoring starts; see
            // start_classic_ca(). Until then, use python's pre-callback defaults.
            _row = 0;
            _col = 0;
            _width = 100;
            _height = 100;
        }
        else
        {
            _row = 0;
            _col = 0;
            _width = 100;
            _height = 100;
        }

        _streamer.set_send_counts(true);
        _streamer.set_send_spectra(false);
    }

    void set_geometry(size_t width, size_t height)
    {
        _width = width;
        _height = height;
    }

    /// First spectrum initializes the model + NNLS routine (python init_fit_routine).
    void init_fit_routine(const data_struct::Spectra<float>& int_spec)
    {
        if (false == _energy_range_set)
        {
            logI << "init fit routine size = " << int_spec.size() << "\n";
            _energy_range = data_struct::get_energy_range<float>(int_spec.size(), &_po.fit_params);
            _model.update_fit_params_values(&_po.fit_params);
            _nnls.initialize_mp(_model, &_po.elements_to_fit, _energy_range);
            _energy_range_set = true;
        }
    }

    /// Process one work item (python fit_spec, lines 192-217).
    void fit_spec(const std::shared_ptr<Work_Item>& item)
    {
        if (false == item->valid)
        {
            return;
        }

        // Apply the attribute-derived geometry, matching python's per-frame updates.
        if (item->has_row)    { _row = item->row; }
        if (item->has_width)  { _width = item->width;  }
        if (item->has_height) { _height = item->height; }
        if (item->has_col)    { _col = item->col; }
        if (item->has_array_counter)
        {
            long c = item->array_counter;
            if (c < 0) { c = 0; }
            if (_width > 0 && static_cast<size_t>(c) > _width) { c = 0; }
            _col = static_cast<size_t>(c);
        }

        if (_width == 0)  { _width = 1; }
        if (_height == 0) { _height = 1; }

        const data_struct::Spectra<float>& spec = item->spec;
        const float elt = item->elt;

        init_fit_routine(spec);
        /*
        logI << "id " << item->unique_id
             << " col " << _col << " width " << _width
             << " row " << _row << " height " << _height << "\n";
        */
        auto sb = std::make_shared<data_struct::Stream_Block<float>>(
            -1, _row, _col, _height, _width, _dataset_directory, _dataset_name);

        std::unordered_map<data_struct::Fitting_Routines,
                           fitting::routines::Base_Fit_Routine<float>*> routines;
        routines[data_struct::Fitting_Routines::NNLS] = &_nnls;
        routines[data_struct::Fitting_Routines::ROI] = &_roi;
        sb->init_fitting_blocks(routines, &_po.elements_to_fit);

        // ROI fit
        _roi.fit_spectra(_model, &spec, &_po.elements_to_fit,
                         sb->fitting_blocks[data_struct::Fitting_Routines::ROI].fit_counts);

        // NNLS fit
        _nnls.fit_spectra(_model, &spec, &_po.elements_to_fit,
                          sb->fitting_blocks[data_struct::Fitting_Routines::NNLS].fit_counts);

        // Normalize NNLS counts by elt (python lines 205-206).
        if (elt > 0.0f)
        {
            auto& nnls_counts = sb->fitting_blocks[data_struct::Fitting_Routines::NNLS].fit_counts;
            for (auto& kv : nnls_counts)
            {
                kv.second /= elt;
            }
        }

        _streamer.stream(sb);

        // Advance col/row (python lines 210-217).
        _col += 1;
        if (_col >= _width)
        {
            _col = 0;
            _row += 1;
            if (_row >= _height)
            {
                _row = 0;
            }
        }
        if (_row >= _height)
        {
            _row = 0;
        }
    }

private:
    const Config& _config;
    data_struct::Params_Override<float>& _po;

    std::string _dataset_directory;
    std::string _dataset_name;

    size_t _row = 0;
    size_t _col = 0;
    size_t _width = 100;
    size_t _height = 100;

    fitting::routines::NNLS_Fit_Routine<float> _nnls;
    fitting::routines::ROI_Fit_Routine<float> _roi;
    fitting::models::Gaussian_Model<float> _model;

    data_struct::Range _energy_range;
    bool _energy_range_set = false;

    workflow::xrf::Spectra_Net_Streamer<float> _streamer{ "43434" };
};

//-----------------------------------------------------------------------------
// Channel Access helpers for the classic_config scalar PVs.
//-----------------------------------------------------------------------------

/// Blocking one-shot CA get of a double scalar. Returns false on any failure.
/// `timeout` bounds each pend; keep it short so startup does not stall when the
/// classic PVs are offline (they only exist during a live scan).
static bool ca_get_double(const std::string& pvname, double& out, double timeout = 2.0)
{
    chid ch = nullptr;
    if (ca_create_channel(pvname.c_str(), nullptr, nullptr, 0, &ch) != ECA_NORMAL)
    {
        return false;
    }
    if (ca_pend_io(timeout) != ECA_NORMAL)
    {
        ca_clear_channel(ch);
        return false;
    }
    double val = 0.0;
    if (ca_get(DBR_DOUBLE, ch, &val) != ECA_NORMAL)
    {
        ca_clear_channel(ch);
        return false;
    }
    if (ca_pend_io(timeout) != ECA_NORMAL)
    {
        ca_clear_channel(ch);
        return false;
    }
    out = val;
    ca_clear_channel(ch);
    return true;
}

// Monitor state shared with the CA callback. The callback re-reads width/height
// just like python's classic_new_row, which leaves row/col untouched.
struct Classic_CA_State
{
    XRF_Stream_Source* source = nullptr;
    std::string width_pv;
    std::string height_pv;
};

static void classic_new_row_cb(struct event_handler_args args)
{
    Classic_CA_State* state = static_cast<Classic_CA_State*>(args.usr);
    if (state == nullptr || state->source == nullptr)
    {
        return;
    }
    double w = 0.0, h = 0.0;
    size_t width = 0, height = 0;
    bool ok = true;
    ok &= ca_get_double(state->width_pv, w);
    ok &= ca_get_double(state->height_pv, h);
    if (ok)
    {
        width = static_cast<size_t>(w);
        height = static_cast<size_t>(h);
        state->source->set_geometry(width, height);
    }
}

//-----------------------------------------------------------------------------

static bool load_config(const std::string& path, Config& config)
{
    std::ifstream in(path);
    if (false == in.is_open())
    {
        logE << "Could not open config file " << path << "\n";
        return false;
    }

    Json::Value root;
    Json::CharReaderBuilder builder;
    std::string errs;
    if (false == Json::parseFromStream(builder, in, &root, &errs))
    {
        logE << "Error parsing json file " << path << " : " << errs << "\n";
        return false;
    }

    if (root.isMember("PVA"))
    {
        config.pva_channel = root["PVA"].asString();
    }
    else
    {
        logE << "Please add 'PVA' to the config file\n";
        return false;
    }

    if (root.isMember("PVA_interferometer"))
    {
        config.pva_interferometer = root["PVA_interferometer"].asString();
    }
    if (root.isMember("node_name"))
    {
        config.node_name = root["node_name"].asString();
    }
    if (root.isMember("pv_host_ip"))
    {
        config.pv_host_ip = root["pv_host_ip"].asString();
    }
    if (root.isMember("pva_queue_size"))
    {
        config.pva_queue_size = root["pva_queue_size"].asInt();
    }

    if (root.isMember("classic_config"))
    {
        const Json::Value& cc = root["classic_config"];
        if (cc.isMember("curr_row_pv") && cc.isMember("height_pv") && cc.isMember("width_pv"))
        {
            config.has_classic = true;
            config.curr_row_pv = cc["curr_row_pv"].asString();
            config.height_pv = cc["height_pv"].asString();
            config.width_pv = cc["width_pv"].asString();
        }
    }

    if (root.isMember("xrf_param_override"))
    {
        const Json::Value& xo = root["xrf_param_override"];
        if (xo.isMember("dataset_dir"))
        {
            config.has_param_override = true;
            config.dataset_dir = xo["dataset_dir"].asString() + "/";
            if (xo.isMember("detector_num"))
            {
                config.detector_num = xo["detector_num"].asInt();
            }
        }
    }

    return true;
}

//-----------------------------------------------------------------------------

int main(int argc, char** argv)
{
    if (argc < 2)
    {
        logE << "Please provide config file as first arg\n";
        return 1;
    }

    const std::string config_path = argv[1];
    if (argc >= 3) { element_henke_filename = argv[2]; }
    if (argc >= 4) { element_csv_filename = argv[3]; }

    logI << "Loading json file " << config_path << "\n";
    Config config;
    if (false == load_config(config_path, config))
    {
        return 1;
    }

    if (config.node_name.empty())
    {
        config.node_name = "node_0";
        logI << "Could not find 'node_name' in config. Using '" << config.node_name << "'\n";
    }

    // Set EPICS address list before any EPICS client is created.
    if (false == config.pv_host_ip.empty())
    {
        setenv("EPICS_PVA_ADDR_LIST", config.pv_host_ip.c_str(), 1);
        setenv("EPICS_PVA_AUTO_ADDR_LIST", "NO", 1);
        setenv("EPICS_CA_ADDR_LIST", config.pv_host_ip.c_str(), 1);
        setenv("EPICS_CA_AUTO_ADDR_LIST", "NO", 1);
    }

    logI << config.node_name << " " << config.pva_channel << "\n";

    // Load reference element info.
    if (false == io::file::load_element_info<float>(element_henke_filename, element_csv_filename))
    {
        logE << "Could not load element info from " << element_henke_filename
             << " and " << element_csv_filename << "\n";
        return 1;
    }

    // Load fit parameter override.
    data_struct::Params_Override<float> po;
    if (config.has_param_override)
    {
        if (false == io::file::load_override_params<float>(config.dataset_dir, config.detector_num, po, true))
        {
            logE << "Could not load override params from " << config.dataset_dir << "\n";
            return 1;
        }
    }
    else
    {
        logE << "No 'xrf_param_override' in config; cannot fit without fit parameters\n";
        return 1;
    }

    XRF_Stream_Source source(config, po);

    // Initialize EPICS Channel Access and classic_config geometry.
    Classic_CA_State ca_state;
    bool ca_initialized = false;
    chid curr_row_chid = nullptr;
    evid curr_row_evid = nullptr;
    if (config.has_classic)
    {
        if (ca_context_create(ca_enable_preemptive_callback) == ECA_NORMAL)
        {
            ca_initialized = true;
            logI << "Reading classic_config geometry PVs over Channel Access...\n";
            double w = 0.0, h = 0.0, r = 0.0;
            bool got_w = ca_get_double(config.width_pv, w);
            bool got_h = ca_get_double(config.height_pv, h);
            bool got_r = ca_get_double(config.curr_row_pv, r);
            if (got_w && got_h)
            {
                source.set_geometry(static_cast<size_t>(w), static_cast<size_t>(h));
            }
            else
            {
                logW << "classic_config PVs not reachable; using default geometry until they appear\n";
            }
            logI << "row " << (got_r ? r : 0) << " height " << (got_h ? h : 0)
                 << " width " << (got_w ? w : 0) << "\n";

            ca_state.source = &source;
            ca_state.width_pv = config.width_pv;
            ca_state.height_pv = config.height_pv;

            if (ca_create_channel(config.curr_row_pv.c_str(), nullptr, nullptr, 0, &curr_row_chid) == ECA_NORMAL
                && ca_pend_io(2.0) == ECA_NORMAL)
            {
                ca_create_subscription(DBR_DOUBLE, 1, curr_row_chid, DBE_VALUE,
                                       classic_new_row_cb, &ca_state, &curr_row_evid);
                ca_flush_io();
            }
            else
            {
                logW << "Could not connect curr_row_pv " << config.curr_row_pv << "\n";
            }
        }
        else
        {
            logW << "Could not create Channel Access context; classic_config disabled\n";
        }
    }

    // Worker thread: pops work items and fits them (python _fit_worker).
    Work_Queue queue;
    const bool has_interf = false == config.pva_interferometer.empty();

    // When interferometer is present we stash spectra by uniqueId and the
    // interferometer monitor drives processing. Mirrors python has_interf path;
    // the python interferometer_monitor only logs, so here we stash and log too.
    std::unordered_map<int, std::shared_ptr<Work_Item>> spectra_dict;
    std::mutex spectra_dict_mutex;

    std::thread worker([&]()
    {
        while (false == g_stop.load())
        {
            std::shared_ptr<Work_Item> item = queue.pop();
            if (item == nullptr)
            {
                break;   // stop() was called
            }
            try
            {
                if (has_interf)
                {
                    // Store spectra; interferometer monitor would consume them.
                    std::lock_guard<std::mutex> lock(spectra_dict_mutex);
                    if (item->valid && item->has_unique_id)
                    {
                        spectra_dict[item->unique_id] = item;
                    }
                }
                else
                {
                    source.fit_spec(item);
                }
            }
            catch (const std::exception& e)
            {
                logE << "Error fitting spectra: " << e.what() << "\n";
            }
        }
    });

    // Set up PVA monitoring via pvaClient.
    PvaClientPtr pva = PvaClient::get("pva");

    const std::string request =
        "record[queueSize=" + std::to_string(config.pva_queue_size) + "]field()";
    logI << request << "\n";

    PvaClientChannelPtr channel = pva->createChannel(config.pva_channel, "pva");
    channel->issueConnect();
    Status connect_status = channel->waitConnect(5.0);
    if (false == connect_status.isOK())
    {
        logE << "Could not connect to PVA channel " << config.pva_channel
             << " : " << connect_status.getMessage() << "\n";
        g_stop.store(true);
        queue.stop();
        worker.join();
        return 1;
    }

    PvaClientMonitorPtr monitor = channel->monitor(request);

    // Optional interferometer monitor (python interferometer_monitor: logs only).
    PvaClientChannelPtr interf_channel;
    PvaClientMonitorPtr interf_monitor;
    if (has_interf)
    {
        interf_channel = pva->createChannel(config.pva_interferometer, "pva");
        interf_channel->issueConnect();
        if (interf_channel->waitConnect(5.0).isOK())
        {
            interf_monitor = interf_channel->monitor("field()");
        }
        else
        {
            logW << "Could not connect interferometer channel " << config.pva_interferometer << "\n";
        }
    }

    std::signal(SIGINT, sigint_handler);
    logI << "Loop started. Press Ctrl+C to exit.\n";

    // Poll the monitor(s). pvaClient's monitor queue buffers updates, so a poll
    // loop with a short wait keeps the fitting on the worker thread.
    while (false == g_stop.load())
    {
        bool got_any = false;

        if (monitor->waitEvent(0.5))
        {
            do
            {
                PvaClientMonitorDataPtr data = monitor->getData();
                PVStructurePtr pv = data->getPVStructure();
                std::shared_ptr<Work_Item> item = parse_ntndarray(pv);
                queue.push(item);
                monitor->releaseEvent();
                got_any = true;
            } while (false == g_stop.load() && monitor->poll());
        }

        if (interf_monitor != nullptr && interf_monitor->waitEvent(0.0))
        {
            do
            {
                // python interferometer_monitor only prints values.
                logI << "interferometer_monitor: update received\n";
                interf_monitor->releaseEvent();
            } while (interf_monitor->poll());
        }

        if (false == got_any)
        {
            // Avoid a busy spin when there is no data.
            std::this_thread::sleep_for(std::chrono::milliseconds(10));
        }
    }

    logI << "\nLoop successfully intercepted by user!\n";

    // Shut down (python source.stop()).
    queue.stop();
    if (worker.joinable())
    {
        worker.join();
    }

    if (ca_initialized)
    {
        if (curr_row_evid != nullptr) { ca_clear_subscription(curr_row_evid); }
        if (curr_row_chid != nullptr) { ca_clear_channel(curr_row_chid); }
        ca_context_destroy();
    }

    return 0;
}

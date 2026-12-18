
#include <optional>

#include <pybind11/pybind11.h>
#include <pybind11/numpy.h>
#include <pybind11/stl.h>
#include <pybind11/chrono.h>
#include <pybind11/functional.h>
#include <pybind11/eigen.h>

#if defined _WIN32 || defined __CYGWIN__
  #ifdef _BUILD_WITH_ZMQ
    #include "winsock2.h"
  #endif
#endif

#include "fitting/models/gaussian_model.h"
#include "fitting/routines/roi_fit_routine.h"
#include "fitting/routines/svd_fit_routine.h"
#include "fitting/routines/param_optimized_fit_routine.h"
#include "fitting/routines/matrix_optimized_fit_routine.h"
#include "fitting/routines/nnls_fit_routine.h"
#include "data_struct/analysis_job.h"
#include "data_struct/stream_block.h"
#include "data_struct/element_info_xraylib.h"
#include "io/net/basic_serializer.h"

#include "io/file/hl_file_io.h"

#include "core/process_streaming.h"
#include "core/process_whole.h"
#include "workflow/xrf/spectra_net_streamer.h"
#include "workflow/xrf/spectra_file_source.h"
#include "workflow/xrf/detector_sum_spectra_source.h"
//#include "workflow/xrf/spectra_net_source.h"
#include "fitting/optimizers/nlopt_optimizer.h"

namespace py = pybind11;

//PYBIND11_MAKE_OPAQUE(std::vector<int>);

// initialize() takes custom_background as a bare ArrayTr<float>* and the matrix
// routines store it (Matrix_Optimized_Fit_Routine::initialize assigns it to
// _custom_background, then dereferences it during fit_spectra). A numpy array
// converted at the call boundary dies when initialize returns, so passing one
// used to leave the routine pointing at freed memory and segfault on the next
// fit. Keep a C++ copy alive on the Python routine object instead.
//
// The parameter is also optional - every C++ call site passes nullptr - so it
// defaults to None rather than being required as it was before.
template<typename T_Routine>
static void local_initialize(py::object self_obj,
	fitting::models::Base_Model<float>& model,
	const Fit_Element_Map_Dict<float>* const elements_to_fit,
	const data_struct::Range energy_range,
	std::optional<data_struct::ArrayTr<float> > custom_background)
{
	T_Routine& self = self_obj.cast<T_Routine&>();
	if (false == custom_background.has_value())
	{
		self.initialize(model, elements_to_fit, energy_range, nullptr);
		return;
	}
	auto* owned = new data_struct::ArrayTr<float>(custom_background.value());
	py::object owner = py::capsule(owned, [](void* p) { delete static_cast<data_struct::ArrayTr<float>*>(p); });
	// Hang the copy off the routine through pybind's own keep-alive list rather
	// than setattr, which needs py::dynamic_attr() on the class. Re-initialising
	// adds another patient instead of replacing the old one, so the earlier
	// copies live until the routine itself is collected.
	py::detail::keep_alive_impl(self_obj, owner);
	self.initialize(model, elements_to_fit, energy_range, owned);
}

#define XRF_INITIALIZE_ARGS \
	py::arg("model"), py::arg("elements_to_fit"), py::arg("energy_range"), \
	py::arg("custom_background") = py::none()

// Both helpers hand back the optimizer's outcome alongside the numbers. Dropping
// it left Python unable to tell a converged fit from one that returned CRASHED,
// EXPLODED or FOUND_NAN - the counts look like ordinary floats either way.
auto local_fit_counts(fitting::routines::Base_Fit_Routine<float>* fit_route,
	const fitting::models::Base_Model<float>& model,
	const Spectra<float>* const spectra,
	const Fit_Element_Map_Dict<float>* const elements_to_fit)
{
	std::unordered_map<std::string, float> out_counts;
	fitting::optimizers::OPTIMIZER_OUTCOME outcome = fit_route->fit_spectra(model, spectra, elements_to_fit, out_counts);
	return std::tuple<fitting::optimizers::OPTIMIZER_OUTCOME, std::unordered_map<std::string, float>>(outcome, out_counts);
}

auto local_fit_spectra(fitting::routines::Base_Fit_Routine<float>* fit_route,
	fitting::models::Base_Model<float>& model,
	const Spectra<float>* const spectra,
	const Fit_Element_Map_Dict<float>* const elements_to_fit)
{
	std::unordered_map<std::string, float> out_counts;
	data_struct::Fit_Parameters<float> fit_params;
	fit_params.append_and_update(model.fit_parameters());

	fitting::optimizers::OPTIMIZER_OUTCOME outcome = fit_route->fit_spectra(model, spectra, elements_to_fit, out_counts);
	for (auto& itr : out_counts)
	{
        
		float val = out_counts.at(itr.first);
		if (val != 0.0)
		{
			fit_params[itr.first] = data_struct::Fit_Param<float>(itr.first, MIN_COUNTS_LIMIT_LOG, MAX_COUNTS_LIMIT_LOG, log10(val), STEP_COUNTS_LIMIT_LOG, E_Bound_Type::LIMITED_LO_HI);
		}
		else
		{
			fit_params[itr.first] = data_struct::Fit_Param<float>(itr.first, MIN_COUNTS_LIMIT_LOG, MAX_COUNTS_LIMIT_LOG, val, STEP_COUNTS_LIMIT_LOG, E_Bound_Type::LIMITED_LO_HI);
		}
        
	}
    
	/*
	for (auto itr = fit_params.begin(); itr != fit_params.end(); itr++)
	{
		logI << itr->first << " " << itr->second.value << "\n";
	}
	*/
	//return model->model_spectrum_mp(&fit_params, elements_to_fit, energy_range);
    return std::tuple<fitting::optimizers::OPTIMIZER_OUTCOME, std::unordered_map<std::string, float>, data_struct::Fit_Parameters<float>>(outcome, out_counts, fit_params);
}

PYBIND11_MODULE(pyxrfmaps, m) {
    m.doc() = R"pbdoc(
        PyXrfMaps
        -----------------------

        .. currentmodule:: pybindings

        .. autosummary::
           :toctree: _generate

    )pbdoc";

    m.attr("have_eigen") = true;
    //sub modules
    //sub module fitting
    py::module fit = m.def_submodule("fitting", "Fitting submodule");
    py::module fm = fit.def_submodule("models", "Fitting models submodule");
    py::module fo = fit.def_submodule("optimizers", "Fitting optimizers submodule");
    py::module fr = fit.def_submodule("routines", "Fitting routines submodule");
    //sub module workflow
    py::module workflow = m.def_submodule("workflow", "Workflow submodule");
    //sub module io
    py::module io = m.def_submodule("io", "IO submodule");
    py::module io_net = io.def_submodule("net", "network submodule");
    py::module io_file = io.def_submodule("file", "file submodule");

    py::enum_<data_struct::Fitting_Routines>(m, "FittingRoutines")
    .value("ROI", data_struct::Fitting_Routines::ROI)
    .value("GAUSS_TAILS", data_struct::Fitting_Routines::GAUSS_TAILS)
    .value("MATRIX", data_struct::Fitting_Routines::GAUSS_MATRIX)
    .value("SVD", data_struct::Fitting_Routines::SVD)
    .value("NNLS", data_struct::Fitting_Routines::NNLS);

    //data structures
    /*
    py::class_<data_struct::Spectra, data_struct::ArrayXr>(m, "Spectra", py::buffer_protocol())
    //py::class_<data_struct::Spectra, data_struct::ArrayXr>(m, "Spectra")
        .def(py::init<size_t>())
        .def("add", &data_struct::Spectra::add)
        .def("recalc_elapsed_livetime", &data_struct::Spectra::recalc_elapsed_livetime)
        .def("set_elapsed_livetime", (void (data_struct::Spectra::*)(real_t)) &data_struct::Spectra::elapsed_livetime )
        .def("get_elapsed_livetime", (const real_t (data_struct::Spectra::*)() const) &data_struct::Spectra::elapsed_livetime)
        .def("set_elapsed_realtime", (void (data_struct::Spectra::*)(real_t)) &data_struct::Spectra::elapsed_realtime )
        .def("get_elapsed_realtime", (const real_t (data_struct::Spectra::*)() const) &data_struct::Spectra::elapsed_realtime)
        .def("set_input_counts", (void (data_struct::Spectra::*)(real_t)) &data_struct::Spectra::input_counts )
        .def("get_input_counts", (const real_t (data_struct::Spectra::*)() const) &data_struct::Spectra::input_counts)
        .def("set_output_counts", (void (data_struct::Spectra::*)(real_t)) &data_struct::Spectra::output_counts )
        .def("get_output_counts", (const real_t (data_struct::Spectra::*)() const) &data_struct::Spectra::output_counts)
        .def("sub_spectra", &data_struct::Spectra::sub_spectra);

        .def_buffer([](data_struct::Spectra &m) -> py::buffer_info {
                return py::buffer_info(
                    m.data(),                               // Pointer to buffer
                    sizeof(real_t),                          // Size of one scalar
                    py::format_descriptor<real_t>::format(), // Python struct-style format descriptor
                    1,                                      // Number of dimensions
                    { m.size() },                 // Buffer dimensions
                    { sizeof(real_t) }             // Strides (in bytes) for each index
                );
            });
*/

    py::class_<data_struct::Spectra_Line<float>>(m, "Spectra_Line", py::buffer_protocol())
        .def(py::init<>())
        .def("__getitem__", [](const data_struct::Spectra_Line<float>&s, size_t i) {
        if (i >= s.size()) throw py::index_error();
        return s[i];
        })
        .def("resize_and_zero", &data_struct::Spectra_Line<float>::resize_and_zero)
        .def("alloc_row_size", &data_struct::Spectra_Line<float>::alloc_row_size)
        .def("recalc_elapsed_livetime", &data_struct::Spectra_Line<float>::recalc_elapsed_livetime)
        .def("size", &data_struct::Spectra_Line<float>::size);

    py::class_<data_struct::Spectra_Volume<float>>(m, "Spectra_Volume", py::buffer_protocol())
        .def(py::init<>())
        .def("__getitem__", [](const data_struct::Spectra_Volume<float>&s, size_t i) {
        if (i >= s.rows()) throw py::index_error();
        return s[i];
        })
        .def("resize_and_zero", &data_struct::Spectra_Volume<float>::resize_and_zero)
        .def("integrate", &data_struct::Spectra_Volume<float>::integrate)
        .def("generate_scaler_maps", &data_struct::Spectra_Volume<float>::generate_scaler_maps)
        .def("cols", &data_struct::Spectra_Volume<float>::cols)
        .def("rows", &data_struct::Spectra_Volume<float>::rows)
        .def("recalc_elapsed_livetime", &data_struct::Spectra_Volume<float>::recalc_elapsed_livetime)
        .def("samples_size", &data_struct::Spectra_Volume<float>::samples_size)
        .def("rank", &data_struct::Spectra_Volume<float>::rank);

    py::class_<data_struct::Element_Info<float>>(m, "ElementInfo")
    .def(py::init<>())
    .def("init_f_energies", &data_struct::Element_Info<float>::init_f_energies)
    .def("init_extra_energies", &data_struct::Element_Info<float>::init_extra_energies)
    // get_energies_between is not bound: it returns its four results through
    // T_real*/size_t* out-parameters, which Python has no way to supply.
    .def("calc_beta", &data_struct::Element_Info<float>::calc_beta)
    .def_readwrite("number", &data_struct::Element_Info<float>::number)
    .def_readwrite("name", &data_struct::Element_Info<float>::name)
    .def_readwrite("density", &data_struct::Element_Info<float>::density)
    .def_readwrite("mass", &data_struct::Element_Info<float>::mass)
    .def_readwrite("xrf", &data_struct::Element_Info<float>::xrf)
    .def_readwrite("xrf_abs_yield", &data_struct::Element_Info<float>::xrf_abs_yield)
    .def_readwrite("yieldD", &data_struct::Element_Info<float>::yieldD)
    .def_readwrite("bindingE", &data_struct::Element_Info<float>::bindingE)
    .def_readwrite("jump", &data_struct::Element_Info<float>::jump)
    .def_readwrite("f1_atomic_scattering_real", &data_struct::Element_Info<float>::f1_atomic_scattering_real)
    .def_readwrite("f2_atomic_scattering_imaginary", &data_struct::Element_Info<float>::f2_atomic_scattering_imaginary)
    .def_readwrite("energies", &data_struct::Element_Info<float>::energies)
    .def_readwrite("extra_energies", &data_struct::Element_Info<float>::extra_energies)
    .def_readwrite("extra_f1", &data_struct::Element_Info<float>::extra_f1)
    .def_readwrite("extra_f2", &data_struct::Element_Info<float>::extra_f2);

    // Every pointer handed out below is owned by the singleton and freed by its
    // clear()/destructor, so each needs an explicit `reference` policy. Without it
    // pybind's default (`automatic` -> take_ownership) makes Python delete the
    // singleton's storage the moment the wrapper is collected.
    py::class_<data_struct::Element_Info_Map<float>>(m, "ElementInfoMap")
    .def_static("inst", &data_struct::Element_Info_Map<float>::inst, py::return_value_policy::reference)
    .def("generate_default_elements", &data_struct::Element_Info_Map<float>::generate_default_elements)
    // Element_Info_Map owns and deletes every pointer it stores.  Clone Python
    // objects at this boundary so Python and the singleton never both own the
    // same allocation.
    .def("add_element", [](data_struct::Element_Info_Map<float>& self,
                            const data_struct::Element_Info<float>& element)
    {
        self.add_element(new data_struct::Element_Info<float>(element));
    })
    .def("calc_beta", &data_struct::Element_Info_Map<float>::calc_beta)
    .def("get_element", (data_struct::Element_Info<float>* (data_struct::Element_Info_Map<float>::*)(int)) &data_struct::Element_Info_Map<float>::get_element, py::return_value_policy::reference)
    .def("get_element", (data_struct::Element_Info<float>* (data_struct::Element_Info_Map<float>::*)(std::string)) &data_struct::Element_Info_Map<float>::get_element, py::return_value_policy::reference)
    .def("contains", &data_struct::Element_Info_Map<float>::contains)
    .def_readwrite("_energies", &data_struct::Element_Info_Map<float>::_energies);

    py::class_<data_struct::Element_Quant<float>>(m, "ElementQuant")
    .def(py::init<>())
    .def_readwrite("weight", &data_struct::Element_Quant<float>::weight)
    .def_readwrite("absorption", &data_struct::Element_Quant<float>::absorption)
    .def_readwrite("transmission_Be", &data_struct::Element_Quant<float>::transmission_Be)
    .def_readwrite("transmission_Ge", &data_struct::Element_Quant<float>::transmission_Ge)
    .def_readwrite("yield", &data_struct::Element_Quant<float>::yield)
    .def_readwrite("transmission_through_Si_detector", &data_struct::Element_Quant<float>::transmission_through_Si_detector)
    .def_readwrite("transmission_through_air", &data_struct::Element_Quant<float>::transmission_through_air)
    .def_readwrite("e_cal_ratio", &data_struct::Element_Quant<float>::e_cal_ratio);

    py::enum_<data_struct::Element_Param_Type>(m, "Element_Param_Type")
    .value("Ka1_Line", data_struct::Element_Param_Type::Ka1_Line)
    .value("Ka2_Line", data_struct::Element_Param_Type::Ka2_Line)
    .value("Kb1_Line", data_struct::Element_Param_Type::Kb1_Line)
    .value("Kb2_Line", data_struct::Element_Param_Type::Kb2_Line)
    .value("La1_Line", data_struct::Element_Param_Type::La1_Line)
    .value("La2_Line", data_struct::Element_Param_Type::La2_Line)
    .value("Lb1_Line", data_struct::Element_Param_Type::Lb1_Line)
    .value("Lb2_Line", data_struct::Element_Param_Type::Lb2_Line)
    .value("Lb3_Line", data_struct::Element_Param_Type::Lb3_Line)
    .value("Lb4_Line", data_struct::Element_Param_Type::Lb4_Line)
    .value("Lg1_Line", data_struct::Element_Param_Type::Lg1_Line)
    .value("Lg2_Line", data_struct::Element_Param_Type::Lg2_Line)
    .value("Lg3_Line", data_struct::Element_Param_Type::Lg3_Line)
    .value("Lg4_Line", data_struct::Element_Param_Type::Lg4_Line)
    .value("Ll_Line", data_struct::Element_Param_Type::Ll_Line)
    .value("Ln_Line", data_struct::Element_Param_Type::Ln_Line)
    .value("Ma1_Line", data_struct::Element_Param_Type::Ma1_Line)
    .value("Ma2_Line", data_struct::Element_Param_Type::Ma2_Line)
    .value("Mb_Line", data_struct::Element_Param_Type::Mb_Line)
    .value("Mg_Line", data_struct::Element_Param_Type::Mg_Line);

    py::class_<data_struct::Element_Energy_Ratio<float>>(m, "Element_Energy_Ratio")
    .def(py::init<float, float, float, Element_Param_Type>())
    .def_readwrite("energy", &data_struct::Element_Energy_Ratio<float>::energy)
    .def_readwrite("ratio", &data_struct::Element_Energy_Ratio<float>::ratio)
    .def_readwrite("mu_fraction", &data_struct::Element_Energy_Ratio<float>::mu_fraction)
    .def_readwrite("ptype", &data_struct::Element_Energy_Ratio<float>::ptype);

	// shared_ptr holder: Fit_Element_Map_Dict stores shared_ptr, so pybind needs a
	// matching holder to hand those elements to Python.
	py::class_<data_struct::Fit_Element_Map<float>, std::shared_ptr<data_struct::Fit_Element_Map<float> > >(m, "Fit_Element_Map")
	.def(py::init<std::string, Element_Info<float>*>(), py::keep_alive<1, 3>())
	.def("center", &data_struct::Fit_Element_Map<float>::center)
	.def("width", &data_struct::Fit_Element_Map<float>::width)
	.def("set_custom_multiply_ratio", &data_struct::Fit_Element_Map<float>::set_custom_multiply_ratio)
	.def("multiply_custom_multiply_ratio", &data_struct::Fit_Element_Map<float>::multiply_custom_multiply_ratio)
	.def("init_energy_ratio_for_detector_element", &data_struct::Fit_Element_Map<float>::init_energy_ratio_for_detector_element)
	.def("full_name", &data_struct::Fit_Element_Map<float>::full_name)
	.def("symbol", &data_struct::Fit_Element_Map<float>::symbol)
	.def("Z", &data_struct::Fit_Element_Map<float>::Z)
	.def("energy_ratios", &data_struct::Fit_Element_Map<float>::energy_ratios)
	.def("energy_ratio_multipliers", &data_struct::Fit_Element_Map<float>::energy_ratio_multipliers)
	.def("width_multi", &data_struct::Fit_Element_Map<float>::width_multi)
	.def("set_as_pileup", &data_struct::Fit_Element_Map<float>::set_as_pileup, py::keep_alive<1, 3>())
	// Borrowed from the Element_Info_Map singleton, not owned by this element.
	.def("pileup_element", &data_struct::Fit_Element_Map<float>::pileup_element, py::return_value_policy::reference)
	.def("shell_type", &data_struct::Fit_Element_Map<float>::shell_type)
	.def("check_binding_energy", &data_struct::Fit_Element_Map<float>::check_binding_energy);

    py::class_<data_struct::Params_Override<float>>(m, "ParamsOverride")
    .def(py::init<>())
    .def_readwrite("dataset_directory", &data_struct::Params_Override<float>::dataset_directory)
    .def_readwrite("detector_num", &data_struct::Params_Override<float>::detector_num)
    .def_readwrite("fit_params", &data_struct::Params_Override<float>::fit_params)
    .def_readwrite("elements_to_fit", &data_struct::Params_Override<float>::elements_to_fit)
    .def_readwrite("detector_element", &data_struct::Params_Override<float>::detector_element)
    //.def_readwrite("si_escape_factor", &data_struct::Params_Override<float>::si_escape_factor)
    //.def_readwrite("ge_escape_factor", &data_struct::Params_Override<float>::ge_escape_factor)
    .def_readwrite("si_escape_enabled", &data_struct::Params_Override<float>::si_escape_enabled)
    //.def_readwrite("ge_escape_enabled", &data_struct::Params_Override<float>::ge_escape_enabled)
    .def_readwrite("fit_snip_width", &data_struct::Params_Override<float>::fit_snip_width)
    .def_readwrite("be_window_thickness", &data_struct::Params_Override<float>::be_window_thickness)
    .def_readwrite("det_chip_thickness", &data_struct::Params_Override<float>::det_chip_thickness)
    .def_readwrite("ge_dead_layer", &data_struct::Params_Override<float>::ge_dead_layer)
    .def_readwrite("us_amp_sens_num", &data_struct::Params_Override<float>::us_amp_sens_num)
    .def_readwrite("us_amp_sens_unit", &data_struct::Params_Override<float>::us_amp_sens_unit)
    .def_readwrite("us_amp_sens_num_set", &data_struct::Params_Override<float>::us_amp_sens_num_set)
    .def_readwrite("us_amp_sens_unit_set", &data_struct::Params_Override<float>::us_amp_sens_unit_set)
    .def_readwrite("ds_amp_sens_num_set", &data_struct::Params_Override<float>::ds_amp_sens_num_set)
    .def_readwrite("ds_amp_sens_unit_set", &data_struct::Params_Override<float>::ds_amp_sens_unit_set)
    .def_readwrite("ds_amp_sens_num", &data_struct::Params_Override<float>::ds_amp_sens_num)
    .def_readwrite("ds_amp_sens_unit", &data_struct::Params_Override<float>::ds_amp_sens_unit)
    .def("fill_elements_from_dict", [&](data_struct::Params_Override<float> &self, py::list elements, std::string detector_element)
        {
            auto elist = elements.cast<std::vector<std::string>>();
            data_struct::Element_Info<float>* detector_info = data_struct::Element_Info_Map<float>::inst()->get_element(detector_element);
            if (detector_info != nullptr)
            {
                for (auto& itr : elist)
                {
                    data_struct::Element_Info<float>* element_info = data_struct::Element_Info_Map<float>::inst()->get_element(itr);
                    auto fit_element_map = std::make_shared<data_struct::Fit_Element_Map<float> >(itr, element_info);
                    fit_element_map->init_energy_ratio_for_detector_element(detector_info);
                    self.elements_to_fit[itr] = fit_element_map;
                }                
            }
            else
            {
                logE << "Could not find element for detector " << detector_element << "\n";
            }
        })
        .def("to_dict",
            [&](data_struct::Params_Override<float>& self)
            {
                py::dict d;
                py::dict dfp;
                py::dict de;

                // fit params
                for (auto itr = self.fit_params.begin(); itr != self.fit_params.end(); itr++)
                {
                    py::dict fp;
                    fp["name"] = itr->second.name;
                    fp["min_val"] = itr->second.min_val;
                    fp["max_val"] = itr->second.max_val;
                    fp["value"] = itr->second.value;
                    fp["step_size"] = itr->second.step_size;
                    fp["bound_type"] = itr->second.bound_type_str();
                    dfp[itr->first.c_str()] = fp;
                }
                d["fit_params"] = dfp;

                for (auto itr : self.elements_to_fit)
                {
                    py::dict df;
                    df["full_name"] = itr.second->full_name();
                    df["shell_type"] = itr.second->shell_type();
                    df["center"] = itr.second->center();
                    df["width"] = itr.second->width();
                    df["symbol"] = itr.second->symbol();
                    df["Z"] = itr.second->Z();
                    df["width_multi"] = itr.second->width_multi();
                    de[itr.first.c_str()] = df;
                }
                d["elements_to_fit"] = de;

                d["dataset_directory"] = self.dataset_directory;
                d["detector_num"] = self.detector_num;
                d["detector_element"] = self.detector_element;
                //d["si_escape_factor"] = self.si_escape_factor;
                //d["ge_escape_factor"] = self.ge_escape_factor;
                d["si_escape_enabled"] = self.si_escape_enabled;
                //d["ge_escape_enabled"] = self.ge_escape_enabled;
                d["fit_snip_width"] = self.fit_snip_width;
                d["be_window_thickness"] = self.be_window_thickness;
                d["det_chip_thickness"] = self.det_chip_thickness;
                d["ge_dead_layer"] = self.ge_dead_layer;
                d["us_amp_sens_num"] = self.us_amp_sens_num;
                d["us_amp_sens_unit"] = self.us_amp_sens_unit;
                d["ds_amp_sens_num"] = self.ds_amp_sens_num;
                d["ds_amp_sens_unit"] = self.ds_amp_sens_unit;
                d["us_amp_sens_num_set"] = self.us_amp_sens_num_set;
                d["us_amp_sens_unit_set"] = self.us_amp_sens_unit_set;
                d["ds_amp_sens_num_set"] = self.ds_amp_sens_num_set;
                d["ds_amp_sens_unit_set"] = self.ds_amp_sens_unit_set;
                d["theta_pv"] = self.theta_pv;
                return d;
            }
        )
        .def("from_dict",
            [&](data_struct::Params_Override<float>& self, const py::dict& d)
            {

                if (d.contains("dataset_directory"))
                {
                    self.dataset_directory = py::cast<std::string>(d["dataset_directory"]);
                }
                if (d.contains("detector_num"))
                {
                    self.detector_num = py::cast<int>(d["detector_num"]);
                }
                if (d.contains("elements_to_fit"))
                {
                    //self.elements_to_fit = py::cast< Fit_Element_Map_Dict<float> >(d["elements_to_fit"]);
                }
                if (d.contains("detector_element"))
                {
                    self.detector_element = py::cast<std::string>(d["detector_element"]);
                }
                if (d.contains("si_escape_factor"))
                {
                //    self.si_escape_factor = py::cast<float>(d["si_escape_factor"]);
                }
                if (d.contains("ge_escape_factor"))
                {
                //    self.ge_escape_factor = py::cast<float>(d["ge_escape_factor"]);
                }
                if (d.contains("si_escape_enabled"))
                {
                    self.si_escape_enabled = py::cast<bool>(d["si_escape_enabled"]);
                }
                if (d.contains("ge_escape_enabled"))
                {
                  //  self.ge_escape_enabled = py::cast<bool>(d["ge_escape_enabled"]);
                }
                if (d.contains("fit_snip_width"))
                {
                    self.fit_snip_width = py::cast<float>(d["fit_snip_width"]);
                }
                if (d.contains("be_window_thickness"))
                {
                    self.be_window_thickness = py::cast<std::string>(d["be_window_thickness"]);
                }
                // ge_dead_layer, det_chip_thickness and theta_pv are std::string.
                // Casting them to float used to compile only because
                // std::string::operator=(char) exists, so a value of 65.0 silently
                // became "A" - and to_dict's own output, being strings, threw.
                if (d.contains("ge_dead_layer"))
                {
                    self.ge_dead_layer = py::cast<std::string>(d["ge_dead_layer"]);
                }
                if (d.contains("det_chip_thickness"))
                {
                    self.det_chip_thickness = py::cast<std::string>(d["det_chip_thickness"]);
                }
                if (d.contains("us_amp_sens_num"))
                {
                    self.us_amp_sens_num = py::cast<float>(d["us_amp_sens_num"]);
                    self.us_amp_sens_num_set = true;
                }
                if (d.contains("us_amp_sens_num_set"))
                {
                    self.us_amp_sens_num_set = py::cast<bool>(d["us_amp_sens_num_set"]);
                }
                if (d.contains("us_amp_sens_unit"))
                {
                    self.us_amp_sens_unit = py::cast<std::string>(d["us_amp_sens_unit"]);
                    self.us_amp_sens_unit_set = true;
                }
                if (d.contains("us_amp_sens_unit_set"))
                {
                    self.us_amp_sens_unit_set = py::cast<bool>(d["us_amp_sens_unit_set"]);
                }
                if (d.contains("ds_amp_sens_num"))
                {
                    self.ds_amp_sens_num = py::cast<float>(d["ds_amp_sens_num"]);
                    self.ds_amp_sens_num_set = true;
                }
                if (d.contains("ds_amp_sens_num_set"))
                {
                    self.ds_amp_sens_num_set = py::cast<bool>(d["ds_amp_sens_num_set"]);
                }
                if (d.contains("ds_amp_sens_unit"))
                {
                    self.ds_amp_sens_unit = py::cast<std::string>(d["ds_amp_sens_unit"]);
                    self.ds_amp_sens_unit_set = true;
                }
                if (d.contains("ds_amp_sens_unit_set"))
                {
                    self.ds_amp_sens_unit_set = py::cast<bool>(d["ds_amp_sens_unit_set"]);
                }
                if (d.contains("theta_pv"))
                {
                    self.theta_pv = py::cast<std::string>(d["theta_pv"]);
                }
            }
        );

    /*
    py::class_<data_struct::Calibration_Curve>(m, "CalibrationCurve")
    .def(py::init<>())
    .def_readwrite("quantifier_name", &data_struct::Calibration_Curve::quantifier_name)
    .def_readwrite("shell_curves", &data_struct::Calibration_Curve::shell_curves)
    .def_readwrite("shell_curves_labels", &data_struct::Calibration_Curve::shell_curves_labels);

    py::class_<data_struct::Quantifiers>(m, "Quantifiers")
    .def(py::init<>())
    .def("resize", &data_struct::Quantifiers::resize)
    .def_readwrite("calib_curves", &data_struct::Quantifiers::calib_curves);

    py::class_<data_struct::Quantification_Standard>(m, "QuantificationStandard")
    .def(py::init<>())
    .def("append_element", &data_struct::Quantification_Standard::append_element)
    .def("processed", &data_struct::Quantification_Standard::processed)
    .def("init_element_quants", &data_struct::Quantification_Standard::init_element_quants)
    .def("generate_calibration_curve", &data_struct::Quantification_Standard::generate_calibration_curve)
    .def_readwrite("quantifier_map", &data_struct::Quantification_Standard::quantifier_map)
    .def_readwrite("element_quants", &data_struct::Quantification_Standard::element_quants)
    .def_readwrite("element_counts", &data_struct::Quantification_Standard::element_counts)
    .def_readwrite("integrated_spectra", &data_struct::Quantification_Standard::integrated_spectra)
    .def_readwrite("standard_filename", &data_struct::Quantification_Standard::standard_filename)
    .def_readwrite("sr_current", &data_struct::Quantification_Standard::sr_current)
    .def_readwrite("US_IC", &data_struct::Quantification_Standard::US_IC)
    .def_readwrite("DS_IC", &data_struct::Quantification_Standard::DS_IC)
    .def_readwrite("beryllium_window_thickness", &data_struct::Quantification_Standard::beryllium_window_thickness)
    .def_readwrite("germanium_dead_layer", &data_struct::Quantification_Standard::germanium_dead_layer)
    .def_readwrite("detector_chip_thickness", &data_struct::Quantification_Standard::detector_chip_thickness)
    .def_readwrite("incident_energy", &data_struct::Quantification_Standard::incident_energy)
    .def_readwrite("airpath", &data_struct::Quantification_Standard::airpath)
    .def_readwrite("detector_element", &data_struct::Quantification_Standard::detector_element);
    */
    py::class_<data_struct::Stream_Fitting_Block<float>>(m, "StreamFittingBlock")
    .def(py::init<>())
    // Borrowed pointer: pin the routine to this block. As with Stream_Block::model,
    // keep_alive goes on the setter alone - def_property hands its extras to the
    // getter too, where argument 2 does not exist.
    .def_property("fit_routine",
        [](data_struct::Stream_Fitting_Block<float>& s) { return s.fit_routine; },
        py::cpp_function([](data_struct::Stream_Fitting_Block<float>& s, fitting::routines::Base_Fit_Routine<float>* routine)
        {
            s.fit_routine = routine;
        }, py::keep_alive<1, 2>()),
        py::return_value_policy::reference_internal)
    .def_readwrite("fit_counts", &data_struct::Stream_Fitting_Block<float>::fit_counts);

    // Declared with a shared_ptr holder: the streaming pipeline passes blocks as
    // data_struct::Stream_Block_Ptr<float>, so pybind must share that ownership
    // rather than use its default unique_ptr holder.
    py::class_<data_struct::Stream_Block<float>, data_struct::Stream_Block_Ptr<float> >(m, "StreamBlock")
    .def(py::init<>())
    .def(py::init<int, size_t, size_t, size_t, size_t>())
    .def(py::init<int, size_t, size_t, size_t, size_t, std::string, std::string>())
    // Takes the borrowed-pointer overload, because Python owns the routines and so
    // cannot hand over a map of unique_ptr.
    //
    // The elements come from a ParamsOverride rather than a plain dict on purpose:
    // the block stores a bare Fit_Element_Map_Dict*, and a dict converted at the
    // call boundary would leave that pointing at a caster temporary that dies on
    // return. ParamsOverride owns a real C++ dict, so &po.elements_to_fit stays
    // valid and keep_alive<1,3> pins the owner for as long as the block lives.
    // keep_alive<1,2> likewise pins the routine dict, and through it the routines.
    .def("init_fitting_blocks", [](data_struct::Stream_Block<float>& self,
            const std::unordered_map<data_struct::Fitting_Routines, fitting::routines::Base_Fit_Routine<float>*>& fit_routines,
            data_struct::Params_Override<float>& po)
        {
            self.init_fitting_blocks(fit_routines, &po.elements_to_fit);
        }, py::keep_alive<1, 2>(), py::keep_alive<1, 3>())
    .def("row", &data_struct::Stream_Block<float>::row)
    .def("col", &data_struct::Stream_Block<float>::col)
    .def("height", &data_struct::Stream_Block<float>::height)
    .def("width", &data_struct::Stream_Block<float>::width)
    .def("is_end_of_row", &data_struct::Stream_Block<float>::is_end_of_row)
    .def("dataset_hash", &data_struct::Stream_Block<float>::dataset_hash)
    .def("detector_number", &data_struct::Stream_Block<float>::detector_number)
    .def("is_end_block", &data_struct::Stream_Block<float>::is_end_block)
    .def_readwrite("fitting_blocks", &data_struct::Stream_Block<float>::fitting_blocks)
    // Read-only: these are std::string* fields governed by a shared del_str_ptr flag,
    // so a setter would either leak or store a pointer to a caster temporary. They
    // are set by the C++ side that owns the strings.
    .def_property_readonly("dataset_directory", [](data_struct::Stream_Block<float>& s)
        {
            return s.dataset_directory != nullptr ? *s.dataset_directory : std::string();
        })
    .def_property_readonly("dataset_name", [](data_struct::Stream_Block<float>& s)
        {
            return s.dataset_name != nullptr ? *s.dataset_name : std::string();
        })
    // The block owns `spectra` (its destructor deletes it), so the setter has to take
    // a copy rather than the address of the Eigen caster's temporary. The getter
    // hands back a numpy view onto the block's own buffer, and None when unset -
    // pybind's Eigen pointer cast does not check for null.
    .def_property("spectra",
        [](py::object self) -> py::object
        {
            auto& s = self.cast<data_struct::Stream_Block<float>&>();
            if (s.spectra == nullptr)
            {
                return py::none();
            }
            return py::cast(s.spectra, py::return_value_policy::reference_internal, self);
        },
        py::cpp_function([](data_struct::Stream_Block<float>& s, const data_struct::Spectra<float>& v)
        {
            delete s.spectra;
            s.spectra = new data_struct::Spectra<float>(v);
        }))
    // Borrowed, and there is no persistent C++ dict behind a Python dict, so this is
    // read-only; assign through set_elements_to_fit(ParamsOverride) instead.
    .def_property_readonly("elements_to_fit", [](data_struct::Stream_Block<float>& s)
        {
            return s.elements_to_fit != nullptr ? *s.elements_to_fit : data_struct::Fit_Element_Map_Dict<float>();
        })
    .def("set_elements_to_fit", [](data_struct::Stream_Block<float>& s, data_struct::Params_Override<float>& po)
        {
            s.elements_to_fit = &po.elements_to_fit;
        }, py::keep_alive<1, 2>())
    .def_readwrite("optimize_fit_params_preset", &data_struct::Stream_Block<float>::optimize_fit_params_preset)
    // Borrowed. keep_alive goes on the setter only: def_property passes its extras to
    // the getter too, and keep_alive<1,2> on a one-argument getter aborts the call
    // with "Could not activate keep_alive!".
    .def_property("model",
        [](data_struct::Stream_Block<float>& s) { return s.model; },
        py::cpp_function([](data_struct::Stream_Block<float>& s, fitting::models::Base_Model<float>* model)
        {
            s.model = model;
        }, py::keep_alive<1, 2>()),
        py::return_value_policy::reference_internal)
    .def_readwrite("theta", &data_struct::Stream_Block<float>::theta);
    

    py::class_<data_struct::Detector<float>>(m, "Detector")
    .def(py::init<>())
    // `model` and `fit_routines` are owned by the Detector (unique_ptr), so they are
    // exposed as borrowed references rather than assignable attributes.
    .def_property_readonly("fit_routines", [](data_struct::Detector<float>& d)
        {
            std::unordered_map<data_struct::Fitting_Routines, fitting::routines::Base_Fit_Routine<float>*> out;
            for (auto& itr : d.fit_routines)
            {
                out[itr.first] = itr.second.get();
            }
            return out;
        }, py::return_value_policy::reference_internal)
    .def_property_readonly("model", [](data_struct::Detector<float>& d)
        {
            return d.model.get();
        }, py::return_value_policy::reference_internal)
    .def_readwrite("quant_standards", &data_struct::Detector<float>::quantification_standards)
    .def_readwrite("fit_params_override_dict", &data_struct::Detector<float>::fit_params_override_dict);

	py::class_<data_struct::Range>(m, "Energy_Range")
	.def(py::init<>())
	.def("count", &data_struct::Range::count)
	.def_readwrite("min", &data_struct::Range::min)
	.def_readwrite("max", &data_struct::Range::max);
	
	py::class_<data_struct::Fit_Param<float> >(m, "Fit_Param")
	.def(py::init<>())
	.def(py::init<std::string, float>())
	.def("bound_type_str", &data_struct::Fit_Param<float>::bound_type_str)
	.def_readwrite("name", &data_struct::Fit_Param<float>::name)
	.def_readwrite("min_val", &data_struct::Fit_Param<float>::min_val)
	.def_readwrite("max_val", &data_struct::Fit_Param<float>::max_val)
	.def_readwrite("value", &data_struct::Fit_Param<float>::value)
	.def_readwrite("step_size", &data_struct::Fit_Param<float>::step_size)
	.def_readwrite("bound_type", &data_struct::Fit_Param<float>::bound_type)
	.def_readwrite("opt_array_index", &data_struct::Fit_Param<float>::opt_array_index);

	py::class_<data_struct::Fit_Parameters<float> >(m, "Fit_Parameters")
	.def(py::init<>())
	.def("add_parameter", &data_struct::Fit_Parameters<float>::add_parameter)
	.def("append_and_update", &data_struct::Fit_Parameters<float>::append_and_update)
	// begin()/end() used to be bound directly, which exposed a raw unordered_map
	// iterator - an unregistered type, so calling either just raised TypeError.
	// These give Python the mapping protocol over the same storage instead.
	.def("__len__", &data_struct::Fit_Parameters<float>::size)
	.def("__contains__", &data_struct::Fit_Parameters<float>::contains)
	.def("__getitem__", [](data_struct::Fit_Parameters<float>& self, const std::string& name) -> data_struct::Fit_Param<float>&
		{
			// operator[] default-constructs a missing key; Python expects KeyError.
			if (false == self.contains(name))
			{
				throw py::key_error(name);
			}
			return self[name];
		}, py::return_value_policy::reference_internal)
	.def("__setitem__", [](data_struct::Fit_Parameters<float>& self, const std::string& name, const data_struct::Fit_Param<float>& param)
		{
			self[name] = param;
		})
	.def("__iter__", [](const data_struct::Fit_Parameters<float>& self)
		{
			return py::make_key_iterator(self.begin(), self.end());
		}, py::keep_alive<0, 1>())
	.def("sum_values", &data_struct::Fit_Parameters<float>::sum_values)
	.def("divide_fit_values_by", &data_struct::Fit_Parameters<float>::divide_fit_values_by)
	.def("contains", &data_struct::Fit_Parameters<float>::contains)
	.def("to_array", &data_struct::Fit_Parameters<float>::to_array)
	.def("names_to_array", &data_struct::Fit_Parameters<float>::names_to_array)
	.def("from_array", (void (data_struct::Fit_Parameters<float>::*)(std::vector<float>&))  &data_struct::Fit_Parameters<float>::from_array)
	.def("from_array", (void (data_struct::Fit_Parameters<float>::*)(const float*, size_t))  &data_struct::Fit_Parameters<float>::from_array)
	.def("set_all_value", &data_struct::Fit_Parameters<float>::set_all_value)
	.def("set_all", &data_struct::Fit_Parameters<float>::set_all)
	.def("update_values", &data_struct::Fit_Parameters<float>::update_values)
	.def("update_and_add_values", &data_struct::Fit_Parameters<float>::update_and_add_values)
	.def("update_and_add_values_gt_zero", &data_struct::Fit_Parameters<float>::update_and_add_values_gt_zero)
	.def("remove", (void (data_struct::Fit_Parameters<float>::*)(Fit_Parameters<float>*)) &data_struct::Fit_Parameters<float>::remove)
	.def("remove", (void (data_struct::Fit_Parameters<float>::*)(std::string)) &data_struct::Fit_Parameters<float>::remove)
	.def("value", &data_struct::Fit_Parameters<float>::value)
	.def("print", &data_struct::Fit_Parameters<float>::print)
	.def("at", &data_struct::Fit_Parameters<float>::at)
	.def("size", &data_struct::Fit_Parameters<float>::size);


    py::class_<data_struct::Analysis_Job<float> >(m, "AnalysisJob")
    .def(py::init<>())
    .def("get_first_detector", &data_struct::Analysis_Job<float>::get_first_detector, py::return_value_policy::reference_internal)
    .def("get_detector", &data_struct::Analysis_Job<float>::get_detector, py::return_value_policy::reference_internal)
    .def("set_optimizer", &data_struct::Analysis_Job<float>::set_optimizer)
    // Returns &_nlopt_optimizer, a member subobject of the job: tie its lifetime to
    // the job rather than letting pybind delete a non-heap address.
    .def("get_optimizer", &data_struct::Analysis_Job<float>::optimizer, py::return_value_policy::reference_internal)
    .def("init_fit_routines", &data_struct::Analysis_Job<float>::init_fit_routines)
    .def_readwrite("command_line", &data_struct::Analysis_Job<float>::command_line)
    .def_readwrite("dataset_directory", &data_struct::Analysis_Job<float>::dataset_directory)
    .def_readwrite("quantification_standard_filename", &data_struct::Analysis_Job<float>::quantification_standard_filename)
    .def_readwrite("theta_pv", &data_struct::Analysis_Job<float>::theta_pv)
    .def_readwrite("dataset_files", &data_struct::Analysis_Job<float>::dataset_files)
    .def_readwrite("optimize_dataset_files", &data_struct::Analysis_Job<float>::optimize_dataset_files)
    .def_readwrite("fitting_routines", &data_struct::Analysis_Job<float>::fitting_routines)
    // Detector is move-only (it owns its model and fit routines), so it cannot be
    // copied out into a Python dict; hand back borrowed pointers instead.
    .def_property_readonly("detectors_meta_data", [](data_struct::Analysis_Job<float>& aj)
        {
            std::map<int, data_struct::Detector<float>*> out;
            for (auto& itr : aj.detectors_meta_data)
            {
                out[itr.first] = &(itr.second);
            }
            return out;
        }, py::return_value_policy::reference_internal)
    .def_readwrite("optimize_fit_params_preset", &data_struct::Analysis_Job<float>::optimize_fit_params_preset)
    .def_readwrite("detector_num_arr", &data_struct::Analysis_Job<float>::detector_num_arr)
    .def_readwrite("num_threads", &data_struct::Analysis_Job<float>::num_threads)
    .def_readwrite("quick_and_dirty", &data_struct::Analysis_Job<float>::quick_and_dirty)
    .def_readwrite("generate_average_h5", &data_struct::Analysis_Job<float>::generate_average_h5)
    .def_readwrite("is_network_source", &data_struct::Analysis_Job<float>::is_network_source)
    .def_readwrite("stream_over_network", &data_struct::Analysis_Job<float>::stream_over_network);

    //fitting models
	py::class_<fitting::models::Base_Model<float> >(fm, "BaseModel");

	py::class_<fitting::models::Gaussian_Model<float> , fitting::models::Base_Model<float> >(fm, "GaussModel")
	.def(py::init<>())
    .def("peak", &fitting::models::Gaussian_Model<float>::peak)
    .def("step", &fitting::models::Gaussian_Model<float>::step)
    .def("tail", &fitting::models::Gaussian_Model<float>::tail)
    .def("elastic_peak", &fitting::models::Gaussian_Model<float>::elastic_peak)
    .def("compton_peak", &fitting::models::Gaussian_Model<float>::compton_peak)
    .def("escape_peak", &fitting::models::Gaussian_Model<float>::escape_peak)
	.def("fit_parameters", &fitting::models::Gaussian_Model<float>::fit_parameters)
	.def("model_spectrum", &fitting::models::Gaussian_Model<float>::model_spectrum)
    .def("model_spectrum_no_label", [](fitting::models::Gaussian_Model<float>& self,
        const Fit_Parameters<float>* const fit_params,
        const Fit_Element_Map_Dict<float>* const elements_to_fit,
        const data_struct::Range energy_range)
        {
            return self.model_spectrum(fit_params, elements_to_fit, nullptr, energy_range);
        })
	.def("model_spectrum_mp", &fitting::models::Gaussian_Model<float>::model_spectrum_mp)
	.def("model_spectrum_element", &fitting::models::Gaussian_Model<float>::model_spectrum_element)
    .def("model_spectrum_element_no_label", [](fitting::models::Gaussian_Model<float>& self,
        const Fit_Parameters<float>* const fit_params,
        const Fit_Element_Map<float>* const element_to_fit,
        const data_struct::ArrayTr<float> ev)
        {
            return self.model_spectrum_element(fit_params, element_to_fit, ev, nullptr);
        })
	.def("set_fit_params_preset", &fitting::models::Gaussian_Model<float>::set_fit_params_preset)
	.def("reset_to_default_fit_params", &fitting::models::Gaussian_Model<float>::reset_to_default_fit_params)
	.def("update_fit_params_values", &fitting::models::Gaussian_Model<float>::update_fit_params_values)
	.def("update_and_add_fit_params_values_gt_zero", &fitting::models::Gaussian_Model<float>::update_and_add_fit_params_values_gt_zero);

    //fitting optimizers
	py::class_<fitting::optimizers::Optimizer<float>>(fo, "Optimizer");

    py::class_<fitting::optimizers::NLOPT_Optimizer<float>, fitting::optimizers::Optimizer<float> >(fo, "nlopt")
    .def(py::init<>())
    .def("minimize", &fitting::optimizers::NLOPT_Optimizer<float>::minimize)
    .def("minimize_func", &fitting::optimizers::NLOPT_Optimizer<float>::minimize_func)
    .def("minimize_quantification", &fitting::optimizers::NLOPT_Optimizer<float>::minimize_quantification);

    //routines
	// Registered before the routines so that fit_spectra/fit_counts, which now
	// return it, get a readable signature rather than the raw C++ type name.
	py::enum_<fitting::optimizers::OPTIMIZER_OUTCOME>(fr, "OPTIMIZER_OUTCOME")
	.value("FOUND_ZERO", fitting::optimizers::OPTIMIZER_OUTCOME::FOUND_ZERO)
	.value("CONVERGED", fitting::optimizers::OPTIMIZER_OUTCOME::CONVERGED)
	.value("TRAPPED", fitting::optimizers::OPTIMIZER_OUTCOME::TRAPPED)
	.value("EXHAUSTED", fitting::optimizers::OPTIMIZER_OUTCOME::EXHAUSTED)
	.value("FAILED", fitting::optimizers::OPTIMIZER_OUTCOME::FAILED)
	.value("CRASHED", fitting::optimizers::OPTIMIZER_OUTCOME::CRASHED)
	.value("EXPLODED", fitting::optimizers::OPTIMIZER_OUTCOME::EXPLODED)
	.value("STOPPED", fitting::optimizers::OPTIMIZER_OUTCOME::STOPPED)
	.value("FOUND_NAN", fitting::optimizers::OPTIMIZER_OUTCOME::FOUND_NAN)
	.value("F_TOL_LT_TOL", fitting::optimizers::OPTIMIZER_OUTCOME::F_TOL_LT_TOL)
	.value("X_TOL_LT_TOL", fitting::optimizers::OPTIMIZER_OUTCOME::X_TOL_LT_TOL)
	.value("G_TOL_LT_TOL", fitting::optimizers::OPTIMIZER_OUTCOME::G_TOL_LT_TOL);

	py::class_<fitting::routines::Base_Fit_Routine<float> >(fr, "base_fit_route");

    py::class_<fitting::routines::ROI_Fit_Routine<float>, fitting::routines::Base_Fit_Routine<float> >(fr, "roi")
    .def(py::init<>())
	.def("fit_spectra", [](fitting::routines::ROI_Fit_Routine<float>& self,
		fitting::models::Base_Model<float>& model,
		const Spectra<float>* const spectra,
		const Fit_Element_Map_Dict<float>* const elements_to_fit)
	{
		return local_fit_spectra(&self, model, spectra, elements_to_fit);
	}, py::call_guard<py::gil_scoped_release>())
	.def("fit_counts", [](fitting::routines::ROI_Fit_Routine<float>& self,
		fitting::models::Base_Model<float>& model,
		const Spectra<float>* const spectra,
		const Fit_Element_Map_Dict<float>* const elements_to_fit)
	{
		return local_fit_counts(&self, model, spectra, elements_to_fit);
	}, py::call_guard<py::gil_scoped_release>())
    .def("get_name", &fitting::routines::ROI_Fit_Routine<float>::get_name)
    .def("initialize", &local_initialize<fitting::routines::ROI_Fit_Routine<float> >, XRF_INITIALIZE_ARGS);

	py::class_<fitting::routines::Param_Optimized_Fit_Routine<float>, fitting::routines::Base_Fit_Routine<float> >(fr, "param_optimized")
		.def(py::init<>())
		.def("fit_spectra", [](fitting::routines::Param_Optimized_Fit_Routine<float>& self,
			fitting::models::Base_Model<float>& model,
			const Spectra<float>* const spectra,
			const Fit_Element_Map_Dict<float>* const elements_to_fit)
	{
		return local_fit_spectra(&self, model, spectra, elements_to_fit);
	}, py::call_guard<py::gil_scoped_release>())
		.def("fit_counts", [](fitting::routines::Param_Optimized_Fit_Routine<float>& self,
			const fitting::models::Base_Model<float>& model,
			const Spectra<float>* const spectra,
			const Fit_Element_Map_Dict<float>* const elements_to_fit)
	{
		return local_fit_counts(&self, model, spectra, elements_to_fit);
	}, py::call_guard<py::gil_scoped_release>())
		.def("fit_spectra_parameters", &fitting::routines::Param_Optimized_Fit_Routine<float>::fit_spectra_parameters)
		.def("get_name", &fitting::routines::Param_Optimized_Fit_Routine<float>::get_name)
		.def("initialize", &local_initialize<fitting::routines::Param_Optimized_Fit_Routine<float> >, XRF_INITIALIZE_ARGS)
		// The routine keeps a bare Optimizer*; pin the optimizer to the routine.
		.def("set_optimizer", &fitting::routines::Param_Optimized_Fit_Routine<float>::set_optimizer, py::keep_alive<1, 2>())
		.def("set_update_coherent_amplitude_on_fit", &fitting::routines::Param_Optimized_Fit_Routine<float>::set_update_coherent_amplitude_on_fit);


    py::class_<fitting::routines::Matrix_Optimized_Fit_Routine<float>, fitting::routines::Param_Optimized_Fit_Routine<float>, fitting::routines::Base_Fit_Routine<float> >(fr, "matrix")
    .def(py::init<>())
	.def("fit_spectra", [](fitting::routines::Matrix_Optimized_Fit_Routine<float>& self,
		fitting::models::Base_Model<float>& model,
		const Spectra<float>* const spectra,
		const Fit_Element_Map_Dict<float>* const elements_to_fit)
	{
		/*
		std::unordered_map<std::string, real_t> out_counts;
		data_struct::Fit_Parameters fit_params = model->fit_parameters();
		data_struct::Range energy_range = data_struct::get_energy_range(spectra->size(), &fit_params);
		self.fit_spectra(model, spectra, elements_to_fit, out_counts);
		for (const auto& itr : out_counts)
		{
			fit_params.add_parameter(Fit_Param(itr.first, itr.second));
		}
		
		Spectra spec_model;
		spec_model.resize(energy_range.count());
		spec_model.setZero(energy_range.count());
		self.model_spectrum(&fit_params, &energy_range, &spec_model);
		return spec_model;
		*/
		return local_fit_spectra(&self, model, spectra, elements_to_fit);
	}, py::call_guard<py::gil_scoped_release>())
	.def("fit_counts", [](fitting::routines::Matrix_Optimized_Fit_Routine<float>& self,
			const fitting::models::Base_Model<float>& model,
			const Spectra<float>* const spectra,
			const Fit_Element_Map_Dict<float>* const elements_to_fit)
	{
		return local_fit_counts(&self, model, spectra, elements_to_fit);
	}, py::call_guard<py::gil_scoped_release>())
    .def("get_name", &fitting::routines::Matrix_Optimized_Fit_Routine<float>::get_name)
    .def("initialize", &local_initialize<fitting::routines::Matrix_Optimized_Fit_Routine<float> >, XRF_INITIALIZE_ARGS);

    py::class_<fitting::routines::NNLS_Fit_Routine<float>, fitting::routines::Matrix_Optimized_Fit_Routine<float>, fitting::routines::Param_Optimized_Fit_Routine<float>, fitting::routines::Base_Fit_Routine<float> >(fr, "nnls")
    .def(py::init<>())
	.def("fit_spectra", [](fitting::routines::NNLS_Fit_Routine<float>& self,
		fitting::models::Base_Model<float>& model,
		const Spectra<float>* const spectra,
		const Fit_Element_Map_Dict<float>* const elements_to_fit)
	{
		return local_fit_spectra(&self, model, spectra, elements_to_fit);
	}, py::call_guard<py::gil_scoped_release>())
	.def("fit_counts", [](fitting::routines::NNLS_Fit_Routine<float>& self,
		fitting::models::Base_Model<float>& model,
		const Spectra<float>* const spectra,
		const Fit_Element_Map_Dict<float>* const elements_to_fit)
	{
		return local_fit_counts(&self, model, spectra, elements_to_fit);
	}, py::call_guard<py::gil_scoped_release>())
    .def("get_name", &fitting::routines::NNLS_Fit_Routine<float>::get_name)
    .def("initialize", &local_initialize<fitting::routines::NNLS_Fit_Routine<float> >, XRF_INITIALIZE_ARGS)
    .def("initialize_mp", &fitting::routines::NNLS_Fit_Routine<float>::initialize_mp);

	py::class_<fitting::routines::SVD_Fit_Routine<float>, fitting::routines::Matrix_Optimized_Fit_Routine<float>, fitting::routines::Param_Optimized_Fit_Routine<float>, fitting::routines::Base_Fit_Routine<float> >(fr, "svd")
		.def(py::init<>())
		.def("fit_spectra", [](fitting::routines::SVD_Fit_Routine<float>& self,
			fitting::models::Base_Model<float>& model,
			const Spectra<float>* const spectra,
			const Fit_Element_Map_Dict<float>* const elements_to_fit)
	{
		return local_fit_spectra(&self, model, spectra, elements_to_fit);
	}, py::call_guard<py::gil_scoped_release>())
		.def("fit_counts", [](fitting::routines::SVD_Fit_Routine<float>& self,
			fitting::models::Base_Model<float>& model,
			const Spectra<float>* const spectra,
			const Fit_Element_Map_Dict<float>* const elements_to_fit)
	{
		return local_fit_counts(&self, model, spectra, elements_to_fit);
	}, py::call_guard<py::gil_scoped_release>())
		.def("get_name", &fitting::routines::SVD_Fit_Routine<float>::get_name)
		.def("initialize", &local_initialize<fitting::routines::SVD_Fit_Routine<float> >, XRF_INITIALIZE_ARGS);


    ////// IO //////
    //hl_file_io
    m.def("check_and_create_dirs", &io::file::check_and_create_dirs);
    //m.def("compare_file_size", &io::file::compare_file_size);
    //m.def("find_all_dataset_files", &io::file::find_all_dataset_files);
    // Everything below that reads a file or runs a scan's worth of fitting releases
    // the GIL: these are long blocking calls, and holding the lock across them stalls
    // every other Python thread, including any callback the pipeline needs to make.
    m.def("generate_h5_averages", &io::file::generate_h5_averages, py::call_guard<py::gil_scoped_release>());
    m.def("generate_fit_routine", &io::file::generate_fit_routine<float>);
    m.def("init_analysis_job_detectors", &io::file::init_analysis_job_detectors<float>, py::call_guard<py::gil_scoped_release>());
    m.def("load_element_info", &io::file::load_element_info<float>, py::call_guard<py::gil_scoped_release>());
    // xraylib alternative to load_element_info: no reference files, and it switches
    // the scattering-factor path over to xraylib as well. Returns False in a build
    // without BUILD_WITH_XRAYLIB. Call it once, before starting any worker threads.
    m.def("load_element_info_from_xraylib", &data_struct::load_element_info_from_xraylib<float>,
          py::call_guard<py::gil_scoped_release>(),
          "Fill the element info singleton from xraylib instead of xrf_library.csv and henke.xdr.");
    m.def("set_use_xraylib", &data_struct::set_use_xraylib,
          "Select xraylib (True) or the Henke tables (False) for scattering factors. "
          "load_element_info_from_xraylib() already sets this; turning it back off after "
          "that call leaves no f1/f2 data to fall back on.");
    m.def("get_use_xraylib", &data_struct::get_use_xraylib);
    m.def("load_and_integrate_spectra_volume", &io::file::load_and_integrate_spectra_volume<float>, py::call_guard<py::gil_scoped_release>());
   // m.def("load_override_params", &io::load_override_params);
	m.def("load_override_params", [](std::string dataset_directory,
									int detector_num,
									bool append_file_name)
	{
		data_struct::Params_Override<float> po;
		io::file::load_override_params<float>(dataset_directory, detector_num, po, append_file_name);
		return po;

	}, py::call_guard<py::gil_scoped_release>());
  ///  m.def("load_quantification_standard", &io::load_quantification_standard);
    m.def("load_spectra_volume", &io::file::load_spectra_volume<float>, py::call_guard<py::gil_scoped_release>());
   // m.def("populate_netcdf_hdf5_files", &io::file::populate_netcdf_hdf5_files);
   // m.def("save_averaged_fit_params", &io::save_averaged_fit_params);
    m.def("save_optimized_fit_params", &io::file::save_optimized_fit_params);
//    m.def("save_volume", &io::save_volume);
   // m.def("sort_dataset_files_by_size", &io::file::sort_dataset_files_by_size);

    // IO NET
    //basic serializer
    py::class_<io::net::Basic_Serializer<float>>(io_net, "BasicSerializer")
    .def(py::init<>())
    .def("encode_counts", &io::net::Basic_Serializer<float>::encode_counts)
    .def("decode_counts", &io::net::Basic_Serializer<float>::decode_counts)
    .def("encode_spectra", &io::net::Basic_Serializer<float>::encode_spectra)
    .def("decode_spectra", &io::net::Basic_Serializer<float>::decode_spectra);

    // IO FILE
    //mda_io
    py::class_<io::file::MDA_IO<float>>(io_file, "MDA_IO")
    .def(py::init<>())
    .def("unload", &io::file::MDA_IO<float>::unload)
    .def("load_spectra_volume", &io::file::MDA_IO<float>::load_spectra_volume, py::call_guard<py::gil_scoped_release>())
    // load_spectra_volume_with_callback is not bound: it pairs a C function
    // pointer with an opaque void* user_data, neither of which Python can
    // supply. Binding it against a std::function would make it usable.
    //.def("find_scaler_index", &io::file::MDA_IO::find_scaler_index)
    .def("get_multiplied_dims", &io::file::mda_get_multiplied_dims)
    .def("get_rank_and_dims", &io::file::mda_get_rank_and_dims);

    io_file.def("get_BASE_FILE_TAGS_TRANSLATION", []()
        {
            return io::file::aps::BASE_FILE_TAGS_TRANSLATION;
        });

    io_file.def("get_FILE_TAGS_TRANSLATION", []()
        {
            return io::file::aps::init_tags<float>();
        });
    
    //NetCDF_IO
    io_file.def("netcdf_load_spectra_line", [](std::string path,
                size_t detector,
                data_struct::Spectra_Line<float>* spec_line)
                {
                    return io::file::NetCDF_IO<float>::inst()->load_spectra_line(path, detector, spec_line);
                }, py::call_guard<py::gil_scoped_release>());
    // netcdf_load_spectra_line_with_callback is not bound, for the same reason as
    // MDA_IO::load_spectra_volume_with_callback above: IO_Callback_Func_Def is a
    // bare function pointer taking an opaque void* user_data, so there is no way
    // to pass a Python callable. Rebinding it around a std::function, invoked
    // under py::gil_scoped_acquire, would make it usable from Python.



    //workflow
    py::class_<workflow::Distributor<data_struct::Stream_Block_Ptr<float>, data_struct::Stream_Block_Ptr<float>>>(workflow, "StreamBlockFittingDistributor")
    .def(py::init<int>())
    .def("setup", [&](workflow::Distributor<data_struct::Stream_Block_Ptr<float>, data_struct::Stream_Block_Ptr<float> >& self)
        {
            self.set_function(proc_spectra_block<float>);
        });

    // keep_alive<1,2> throughout this section: a Source stores bare pointers to the
    // job, sink and distributor it is wired to, so each must outlive the source.
    // gil_scoped_release on everything that blocks or joins a thread: without it the
    // interpreter lock is held for the whole call, and a sink worker calling back
    // into Python cannot acquire it.
    py::class_<workflow::xrf::Spectra_File_Source<float> >(workflow, "SpectraFileSource")
    .def(py::init<>())
    .def(py::init<data_struct::Analysis_Job<float>*>(), py::keep_alive<1, 2>())
    .def("connect_sink", &workflow::Source<data_struct::Stream_Block_Ptr<float>>::connect_sink, py::keep_alive<1, 2>())
    .def("connect_distributor", [&](workflow::xrf::Spectra_File_Source<float>& self, workflow::Distributor<data_struct::Stream_Block_Ptr<float>, data_struct::Stream_Block_Ptr<float> >* dist)
    {
        self.connect_distributor(dist);
    }, py::keep_alive<1, 2>())
    .def("set_init_fitting_routines", &workflow::xrf::Spectra_File_Source<float>::set_init_fitting_routines)
    .def("load_netcdf_line", &workflow::xrf::Spectra_File_Source<float>::load_netcdf_line, py::call_guard<py::gil_scoped_release>())
    .def("load_netcdf_line_custom_filename", &workflow::xrf::Spectra_File_Source<float>::load_netcdf_line_custom_filename, py::call_guard<py::gil_scoped_release>())
    .def("run", &workflow::xrf::Spectra_File_Source<float>::run, py::call_guard<py::gil_scoped_release>());

    py::class_<workflow::xrf::Detector_Sum_Spectra_Source<float>, workflow::xrf::Spectra_File_Source<float>>(workflow, "DetectorSumSpectraFileSource")
    .def(py::init<>())
    .def(py::init<data_struct::Analysis_Job<float>*>(), py::keep_alive<1, 2>())
    .def("connect_sink", &workflow::Source<data_struct::Stream_Block_Ptr<float>>::connect_sink, py::keep_alive<1, 2>())
    //.def("connect_distributor", &workflow::Source<data_struct::Stream_Block_Ptr<float>>::connect_distributor)
    .def("connect_distributor", [&](workflow::xrf::Detector_Sum_Spectra_Source<float>& self, workflow::Distributor<data_struct::Stream_Block_Ptr<float>, data_struct::Stream_Block_Ptr<float> >* dist)
    {
        self.connect_distributor(dist);
    }, py::keep_alive<1, 2>())
    .def("set_init_fitting_routines", &workflow::xrf::Spectra_File_Source<float>::set_init_fitting_routines)
    .def("load_netcdf_line", &workflow::xrf::Spectra_File_Source<float>::load_netcdf_line, py::call_guard<py::gil_scoped_release>())
    .def("run", &workflow::xrf::Spectra_File_Source<float>::run, py::call_guard<py::gil_scoped_release>());

    py::class_<workflow::Sink<data_struct::Stream_Block_Ptr<float>> >(workflow, "StreamBlockSink")
    .def(py::init<>())
    //.def("connect_distributor", [&](workflow::Sink<float>& self, workflow::Distributor<data_struct::Stream_Block_Ptr<float>, data_struct::Stream_Block_Ptr<float> >* dist)
    //{
    //    self.connect(dist);
    //});
    //.def("connect", &workflow::Sink<float>::connect)
        //<workflow::Distributor<data_struct::Stream_Block_Ptr<float>, data_struct::Stream_Block_Ptr<float>>*>
    .def("set_function", &workflow::Sink<data_struct::Stream_Block_Ptr<float>>::set_function)
    // start() joins any previous worker, and stop()/wait_and_stop() block until the
    // worker exits. The worker is what calls the Python function installed by
    // set_function, so holding the GIL across any of these deadlocks the pipeline.
    .def("start", &workflow::Sink<data_struct::Stream_Block_Ptr<float>>::start, py::call_guard<py::gil_scoped_release>())
    .def("stop", &workflow::Sink<data_struct::Stream_Block_Ptr<float>>::stop, py::call_guard<py::gil_scoped_release>())
    .def("wait_and_stop", &workflow::Sink<data_struct::Stream_Block_Ptr<float>>::wait_and_stop, py::call_guard<py::gil_scoped_release>())
    .def("sink_function", &workflow::Sink<data_struct::Stream_Block_Ptr<float>>::sink_function);
#ifdef _BUILD_WITH_ZMQ
    py::class_<workflow::xrf::Spectra_Net_Streamer<float>, workflow::Sink<data_struct::Stream_Block_Ptr<float>> >(workflow, "SpectraNetStreamer")
    .def(py::init<std::string>())
    .def("set_send_counts", &workflow::xrf::Spectra_Net_Streamer<float>::set_send_counts)
    .def("set_send_spectra", &workflow::xrf::Spectra_Net_Streamer<float>::set_send_spectra)
    .def("set_verbose", &workflow::xrf::Spectra_Net_Streamer<float>::set_verbose)
    .def("stream", &workflow::xrf::Spectra_Net_Streamer<float>::stream, py::call_guard<py::gil_scoped_release>())
    .def("connect_distributor", [&](workflow::xrf::Spectra_Net_Streamer<float>&self, workflow::Distributor<data_struct::Stream_Block_Ptr<float>, data_struct::Stream_Block_Ptr<float> >* dist)
    {
        self.connect(dist);
    }, py::keep_alive<1, 2>());
   
#endif


    //process_streaming
    m.def("proc_spectra_block", &proc_spectra_block<float>, py::call_guard<py::gil_scoped_release>());
//    m.def("run_stream_pipeline", &run_stream_pipeline);

    //process_whole
    //m.def("generate_fit_count_dict", &generate_fit_count_dict<real_t>);
    m.def("fit_single_spectra", &fit_single_spectra<float>, py::call_guard<py::gil_scoped_release>());
   // m.def("optimize_integrated_fit_params", &optimize_integrated_fit_params);
    m.def("generate_optimal_params", &generate_optimal_params, py::call_guard<py::gil_scoped_release>());
   // m.def("generate_optimal_params_mp", &generate_optimal_params_mp);
    m.def("proc_spectra", &proc_spectra<float>, py::call_guard<py::gil_scoped_release>());
    m.def("process_dataset_files", &process_dataset_files<float>, py::call_guard<py::gil_scoped_release>());
    m.def("perform_quantification", &perform_quantification, py::call_guard<py::gil_scoped_release>());
    //m.def("average_quantification", &average_quantification);

	m.def("get_energy_range", (data_struct::Range (*)(size_t, const Fit_Parameters<float>* const)) &data_struct::get_energy_range);
    m.def("snip_background", (data_struct::ArrayTr<float> (*)(const data_struct::Spectra<float>* const, float, float, float, float, float, float)) &data_struct::snip_background);

#ifdef VERSION_INFO
    m.attr("__version__") = VERSION_INFO;
#else
    m.attr("__version__") = "dev";
#endif
}



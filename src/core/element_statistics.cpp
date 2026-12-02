/***
Copyright (c) 2016, UChicago Argonne, LLC. All rights reserved.
***/

#include "core/element_statistics.h"

#include "data_struct/element_info.h"
#include "io/file/aps/aps_roi.h"
#include "io/file/hdf5_raii.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <limits>
#include <map>
#include <set>
#include <sstream>
#include <unordered_map>
#include <vector>

namespace
{

using Pixel = std::pair<int, int>;
using RoiMap = std::map<std::string, std::vector<Pixel>>;

constexpr hsize_t MAX_CHANNELS = 100000;
constexpr hsize_t MAX_IMAGE_DIMENSION = 1000000;
constexpr size_t MAX_STRING_BYTES = 4096;
constexpr size_t MAX_STRING_ITEMS = 2000000;

struct Running_Statistics
{
    size_t count = 0;
    double sum = 0.0;
    double mean = 0.0;
    double m2 = 0.0;
    double minimum = std::numeric_limits<double>::infinity();
    double maximum = -std::numeric_limits<double>::infinity();

    void add(double value)
    {
        if (!std::isfinite(value))
        {
            return;
        }
        count++;
        sum += value;
        minimum = std::min(minimum, value);
        maximum = std::max(maximum, value);
        const double delta = value - mean;
        mean += delta / static_cast<double>(count);
        m2 += delta * (value - mean);
    }

    double standard_deviation() const
    {
        return count == 0 ? 0.0 : std::sqrt(std::max(0.0, m2 / static_cast<double>(count)));
    }
};

struct Csv_Row
{
    std::string dataset;
    size_t detector = 0;
    std::string analysis;
    std::string roi;
    std::string element;
    std::string normalizer;
    Running_Statistics statistics;
};

io::file::H5Dataset open_optional_dataset(hid_t parent, const std::string& name)
{
    hid_t dataset = -1;
    H5E_BEGIN_TRY
    {
        dataset = H5Dopen2(parent, name.c_str(), H5P_DEFAULT);
    }
    H5E_END_TRY
    return io::file::H5Dataset(dataset);
}

bool checked_product(hsize_t lhs, hsize_t rhs, size_t& result)
{
    if (lhs > static_cast<hsize_t>(std::numeric_limits<size_t>::max()) ||
        rhs > static_cast<hsize_t>(std::numeric_limits<size_t>::max()))
    {
        return false;
    }
    const size_t left = static_cast<size_t>(lhs);
    const size_t right = static_cast<size_t>(rhs);
    if (left != 0 && right > std::numeric_limits<size_t>::max() / left)
    {
        return false;
    }
    result = left * right;
    return true;
}

std::string trim_hdf5_string(const char* data, size_t length)
{
    size_t end = 0;
    while (end < length && data[end] != '\0')
    {
        end++;
    }
    while (end > 0 && (data[end - 1] == ' ' || data[end - 1] == '\0'))
    {
        end--;
    }
    return std::string(data, end);
}

bool read_string_dataset(hid_t parent, const std::string& name,
                         std::vector<std::string>& values,
                         std::vector<hsize_t>* dimensions = nullptr)
{
    auto dataset = open_optional_dataset(parent, name);
    if (!dataset)
    {
        return false;
    }
    auto space = io::file::h5_get_space(dataset);
    auto type = io::file::h5_get_type(dataset);
    if (!space || !type || H5Tget_class(type) != H5T_STRING)
    {
        logW << name << " is not a valid string dataset\n";
        return false;
    }

    const int rank = H5Sget_simple_extent_ndims(space);
    if (rank < 1 || rank > 2)
    {
        logW << name << " has unsupported rank " << rank << "\n";
        return false;
    }
    std::vector<hsize_t> dims(static_cast<size_t>(rank), 0);
    if (H5Sget_simple_extent_dims(space, dims.data(), nullptr) < 0)
    {
        return false;
    }
    size_t count = 1;
    for (hsize_t dim : dims)
    {
        size_t next = 0;
        if (dim == 0 || dim > MAX_CHANNELS || !checked_product(count, dim, next) ||
            next > MAX_STRING_ITEMS)
        {
            logW << name << " has invalid dimensions\n";
            return false;
        }
        count = next;
    }

    values.clear();
    values.reserve(count);
    if (H5Tis_variable_str(type) > 0)
    {
        std::vector<char*> raw;
        try
        {
            raw.assign(count, nullptr);
        }
        catch (const std::exception& exception)
        {
            logW << "Could not allocate strings for " << name << ": " << exception.what() << "\n";
            return false;
        }
        if (H5Dread(dataset, type, H5S_ALL, H5S_ALL, H5P_DEFAULT, raw.data()) < 0)
        {
            return false;
        }
        for (char* item : raw)
        {
            values.emplace_back(item == nullptr ? "" : item);
        }
        if (H5Dvlen_reclaim(type, space, H5P_DEFAULT, raw.data()) < 0)
        {
            logW << "Could not reclaim variable strings from " << name << "\n";
        }
    }
    else
    {
        const size_t width = H5Tget_size(type);
        if (width == 0 || width > MAX_STRING_BYTES || count > std::numeric_limits<size_t>::max() / width)
        {
            logW << name << " has an invalid string width\n";
            return false;
        }
        std::vector<char> raw;
        try
        {
            raw.assign(count * width, 0);
        }
        catch (const std::exception& exception)
        {
            logW << "Could not allocate strings for " << name << ": " << exception.what() << "\n";
            return false;
        }
        if (H5Dread(dataset, type, H5S_ALL, H5S_ALL, H5P_DEFAULT, raw.data()) < 0)
        {
            return false;
        }
        for (size_t i = 0; i < count; i++)
        {
            values.push_back(trim_hdf5_string(raw.data() + i * width, width));
        }
    }
    if (dimensions != nullptr)
    {
        *dimensions = std::move(dims);
    }
    return true;
}

bool get_cube_dimensions(hid_t dataset, const std::string& name,
                         std::array<hsize_t, 3>& dimensions)
{
    auto space = io::file::h5_get_space(dataset);
    if (!space || H5Sget_simple_extent_ndims(space) != 3 ||
        H5Sget_simple_extent_dims(space, dimensions.data(), nullptr) < 0)
    {
        logW << name << " must be a rank-3 dataset\n";
        return false;
    }
    size_t pixels = 0;
    if (dimensions[0] == 0 || dimensions[0] > MAX_CHANNELS ||
        dimensions[1] == 0 || dimensions[1] > MAX_IMAGE_DIMENSION ||
        dimensions[2] == 0 || dimensions[2] > MAX_IMAGE_DIMENSION ||
        !checked_product(dimensions[1], dimensions[2], pixels) ||
        pixels > std::vector<double>().max_size())
    {
        logW << name << " has invalid or excessive dimensions\n";
        return false;
    }
    return true;
}

bool read_cube_plane(hid_t dataset, const std::array<hsize_t, 3>& dimensions,
                     hsize_t index, std::vector<double>& values)
{
    if (index >= dimensions[0])
    {
        return false;
    }
    size_t pixel_count = 0;
    if (!checked_product(dimensions[1], dimensions[2], pixel_count))
    {
        return false;
    }
    try
    {
        values.assign(pixel_count, 0.0);
    }
    catch (const std::exception& exception)
    {
        logW << "Could not allocate an analyzed image plane: " << exception.what() << "\n";
        return false;
    }

    auto file_space = io::file::h5_get_space(dataset);
    const hsize_t offset[3] = { index, 0, 0 };
    const hsize_t count[3] = { 1, dimensions[1], dimensions[2] };
    const hsize_t memory_dims[2] = { dimensions[1], dimensions[2] };
    auto memory_space = io::file::h5_create_space(2, memory_dims);
    if (!file_space || !memory_space ||
        H5Sselect_hyperslab(file_space, H5S_SELECT_SET, offset, nullptr, count, nullptr) < 0 ||
        H5Dread(dataset, H5T_NATIVE_DOUBLE, memory_space, file_space, H5P_DEFAULT, values.data()) < 0)
    {
        values.clear();
        return false;
    }
    return true;
}

std::string canonical_scaler_name(std::string name)
{
    name.erase(std::remove_if(name.begin(), name.end(), [](unsigned char value) {
        return std::isspace(value) != 0;
    }), name.end());
    std::transform(name.begin(), name.end(), name.begin(), [](unsigned char value) {
        return static_cast<char>(std::tolower(value));
    });
    if (name == "sr_current") return STR_SR_CURRENT;
    if (name == "us_ic" || name == "upstream_ionchamber") return STR_US_IC;
    if (name == "ds_ic" || name == "downstream_ionchamber") return STR_DS_IC;
    return "";
}

bool load_scalers(hid_t file, hsize_t rows, hsize_t columns,
                  std::map<std::string, std::vector<double>>& scalers)
{
    auto values = open_optional_dataset(file, "/MAPS/Scalers/Values");
    std::vector<std::string> names;
    if (!values || !read_string_dataset(file, "/MAPS/Scalers/Names", names))
    {
        return false;
    }
    std::array<hsize_t, 3> dimensions{};
    if (!get_cube_dimensions(values, "/MAPS/Scalers/Values", dimensions) ||
        dimensions[0] != names.size() || dimensions[1] != rows || dimensions[2] != columns)
    {
        logW << "Scaler dimensions do not match analyzed maps\n";
        return false;
    }
    for (hsize_t i = 0; i < dimensions[0]; i++)
    {
        const std::string canonical = canonical_scaler_name(names[static_cast<size_t>(i)]);
        if (!canonical.empty() && !scalers.contains(canonical))
        {
            std::vector<double> plane;
            if (read_cube_plane(values, dimensions, i, plane))
            {
                scalers.emplace(canonical, std::move(plane));
            }
        }
    }
    return !scalers.empty();
}

bool load_calibration(hid_t file, const std::string& analysis,
                      const std::string& scaler,
                      std::unordered_map<std::string, double>& calibration)
{
    const std::string base = "/MAPS/Quantification/Calibration/" + analysis + "/";
    auto curve = open_optional_dataset(file, base + STR_CALIB_CURVE + scaler);
    std::vector<std::string> labels;
    std::vector<hsize_t> label_dimensions;
    if (!curve || !read_string_dataset(file, base + STR_CALIB_LABELS, labels, &label_dimensions))
    {
        return false;
    }
    auto curve_space = io::file::h5_get_space(curve);
    if (!curve_space || H5Sget_simple_extent_ndims(curve_space) != 2)
    {
        return false;
    }
    hsize_t curve_dimensions[2] = { 0, 0 };
    if (H5Sget_simple_extent_dims(curve_space, curve_dimensions, nullptr) < 0 ||
        label_dimensions.size() != 2 || label_dimensions[0] != curve_dimensions[0] ||
        label_dimensions[1] != curve_dimensions[1] || curve_dimensions[0] == 0 ||
        curve_dimensions[0] > 16 || curve_dimensions[1] == 0 || curve_dimensions[1] > MAX_CHANNELS)
    {
        logW << "Calibration labels and curve dimensions do not match for " << analysis << "\n";
        return false;
    }
    size_t value_count = 0;
    if (!checked_product(curve_dimensions[0], curve_dimensions[1], value_count))
    {
        return false;
    }
    std::vector<double> values;
    try
    {
        values.assign(value_count, 0.0);
    }
    catch (const std::exception& exception)
    {
        logW << "Could not allocate calibration curve values: " << exception.what() << "\n";
        return false;
    }
    if (H5Dread(curve, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, values.data()) < 0)
    {
        return false;
    }
    for (size_t i = 0; i < value_count; i++)
    {
        if (!labels[i].empty() && std::isfinite(values[i]) && values[i] != 0.0)
        {
            calibration[labels[i]] = values[i];
        }
    }
    return !calibration.empty();
}

bool is_element_channel(const std::string& name)
{
    std::string symbol = name;
    if (symbol.size() > 2 &&
        (symbol.ends_with("_L") || symbol.ends_with("_M")))
    {
        symbol.resize(symbol.size() - 2);
    }
    return std::find(std::begin(data_struct::Element_Symbols) + 1,
                     std::end(data_struct::Element_Symbols), symbol) !=
           std::end(data_struct::Element_Symbols);
}

Running_Statistics calculate_statistics(const std::vector<double>& values,
                                        hsize_t rows, hsize_t columns,
                                        const std::vector<Pixel>* pixels,
                                        const std::vector<double>* scaler = nullptr,
                                        double calibration = 1.0)
{
    Running_Statistics result;
    auto add_index = [&](size_t index) {
        if (index >= values.size()) return;
        double value = values[index];
        if (scaler != nullptr)
        {
            if (index >= scaler->size() || !std::isfinite((*scaler)[index]) ||
                (*scaler)[index] == 0.0 || !std::isfinite(calibration) || calibration == 0.0)
            {
                return;
            }
            value /= calibration * (*scaler)[index];
        }
        result.add(value);
    };

    if (pixels == nullptr)
    {
        for (size_t i = 0; i < values.size(); i++) add_index(i);
    }
    else
    {
        std::set<size_t> unique_indices;
        for (const Pixel& pixel : *pixels)
        {
            if (pixel.first < 0 || pixel.second < 0 ||
                static_cast<hsize_t>(pixel.first) >= columns ||
                static_cast<hsize_t>(pixel.second) >= rows)
            {
                continue;
            }
            const size_t index = static_cast<size_t>(pixel.second) * static_cast<size_t>(columns) +
                                 static_cast<size_t>(pixel.first);
            unique_indices.insert(index);
        }
        for (size_t index : unique_indices) add_index(index);
    }
    return result;
}

std::string remove_extension(const std::string& filename)
{
    const std::filesystem::path path(filename);
    return path.stem().string();
}

bool roi_matches_dataset(const std::string& roi_filename, const std::string& dataset)
{
    const std::string dataset_name = std::filesystem::path(dataset).filename().string();
    const std::string dataset_stem = remove_extension(dataset_name);
    const std::string extension = std::filesystem::path(roi_filename).extension().string();
    std::string key = remove_extension(roi_filename);
    if (extension == ".roi")
    {
        const size_t separator = key.find_first_of("_-");
        if (separator != std::string::npos) key.resize(separator);
    }
    return key == dataset_name || key == dataset_stem;
}

RoiMap load_dataset_rois(const std::filesystem::path& roi_directory,
                         const std::string& dataset)
{
    RoiMap combined;
    std::error_code error;
    if (!std::filesystem::is_directory(roi_directory, error) || error)
    {
        return combined;
    }
    for (std::filesystem::directory_iterator iterator(roi_directory, error), end;
         !error && iterator != end; iterator.increment(error))
    {
        if (!iterator->is_regular_file(error) || error) continue;
        const std::string filename = iterator->path().filename().string();
        const std::string extension = iterator->path().extension().string();
        if ((extension != ".roi" && extension != ".r0i") || !roi_matches_dataset(filename, dataset))
        {
            continue;
        }
        RoiMap loaded;
        bool success = false;
        if (extension == ".r0i")
        {
            std::unordered_map<std::string, data_struct::Spectra<double>> spectra;
            success = io::file::aps::load_v10_rois(iterator->path().string(), loaded, spectra);
        }
        else
        {
            success = io::file::aps::load_v9_rois(iterator->path().string(), loaded);
        }
        if (!success)
        {
            logW << "Could not load ROI file " << iterator->path().string() << "\n";
            continue;
        }
        for (auto& item : loaded)
        {
            std::string name = item.first;
            if (combined.contains(name)) name = remove_extension(filename) + ":" + name;
            combined.emplace(std::move(name), std::move(item.second));
        }
    }
    if (error)
    {
        logW << "Could not finish scanning ROI directory " << roi_directory.string()
             << ": " << error.message() << "\n";
    }
    return combined;
}

// The averaged file - every detector combined into one map, written with no
// detector number appended - is addressed as (size_t)-1 throughout XRF-Maps;
// see process_whole.cpp and process_whole.h, which build its filename the same
// way. Statistics have to understand the same sentinel or the averaged maps
// cannot be exported at all.
constexpr size_t AVERAGED_DETECTOR = static_cast<size_t>(-1);

// "" for the averaged file, the number itself otherwise.
std::string detector_suffix(size_t detector)
{
    return detector == AVERAGED_DETECTOR ? std::string() : std::to_string(detector);
}

// Written to the csv's detector column. Signed so the averaged file comes out
// as -1 - the value the user asks for - rather than SIZE_MAX, and so the column
// stays numeric for anything parsing it.
long long detector_column(size_t detector)
{
    return detector == AVERAGED_DETECTOR ? -1LL : static_cast<long long>(detector);
}

std::string csv_escape(const std::string& value)
{
    if (value.find_first_of(",\"\r\n") == std::string::npos) return value;
    std::string escaped = "\"";
    for (char character : value)
    {
        if (character == '\"') escaped += '\"';
        escaped += character;
    }
    escaped += '\"';
    return escaped;
}

void write_row(std::ofstream& output, const Csv_Row& row)
{
    const Running_Statistics& stats = row.statistics;
    output << csv_escape(row.dataset) << ',' << detector_column(row.detector) << ','
           << csv_escape(row.analysis) << ',' << csv_escape(row.roi) << ','
           << csv_escape(row.element) << ',' << csv_escape(row.normalizer) << ','
           << stats.count << ',' << stats.sum << ',' << stats.mean << ','
           << stats.standard_deviation() << ',' << stats.minimum << ',' << stats.maximum << '\n';
}

bool process_analyzed_file(const std::filesystem::path& path,
                           const std::string& dataset, size_t detector,
                           const RoiMap& rois,
                           std::vector<Csv_Row>& count_rows,
                           std::vector<Csv_Row>& quantified_rows)
{
    auto file = io::file::h5_open_file(path.string());
    if (!file) return false;

    bool found_analysis = false;
    const std::array<std::string, 5> analyses = {
        STR_FIT_ROI, STR_FIT_GAUSS_MATRIX, STR_FIT_SVD, STR_FIT_NNLS, STR_FIT_GPU_NNLS
    };
    const std::array<std::string, 3> normalizers = { STR_SR_CURRENT, STR_US_IC, STR_DS_IC };

    for (const std::string& analysis : analyses)
    {
        const std::string base = "/MAPS/" + STR_XRF_ANALYZED + "/" + analysis + "/";
        auto counts = open_optional_dataset(file, base + STR_COUNTS_PER_SEC);
        std::vector<std::string> channel_names;
        if (!counts || !read_string_dataset(file, base + STR_CHANNEL_NAMES, channel_names)) continue;

        std::array<hsize_t, 3> dimensions{};
        if (!get_cube_dimensions(counts, base + STR_COUNTS_PER_SEC, dimensions) ||
            channel_names.size() != dimensions[0])
        {
            logW << "Channel names do not match map count in " << path.string() << " for " << analysis << "\n";
            continue;
        }
        found_analysis = true;

        std::map<std::string, std::vector<double>> scalers;
        load_scalers(file, dimensions[1], dimensions[2], scalers);
        std::map<std::string, std::unordered_map<std::string, double>> calibrations;
        for (const std::string& normalizer : normalizers)
        {
            load_calibration(file, analysis, normalizer, calibrations[normalizer]);
        }

        for (hsize_t channel = 0; channel < dimensions[0]; channel++)
        {
            const std::string& element = channel_names[static_cast<size_t>(channel)];
            if (!is_element_channel(element)) continue;
            std::vector<double> plane;
            if (!read_cube_plane(counts, dimensions, channel, plane))
            {
                logW << "Could not read " << element << " map from " << path.string() << "\n";
                continue;
            }

            auto append_region = [&](const std::string& roi_name, const std::vector<Pixel>* pixels) {
                Running_Statistics count_stats = calculate_statistics(
                    plane, dimensions[1], dimensions[2], pixels);
                if (count_stats.count > 0)
                {
                    count_rows.push_back({ dataset, detector, analysis, roi_name, element, "", count_stats });
                }
                for (const std::string& normalizer : normalizers)
                {
                    if (!scalers.contains(normalizer) ||
                        !calibrations[normalizer].contains(element)) continue;
                    Running_Statistics quant_stats = calculate_statistics(
                        plane, dimensions[1], dimensions[2], pixels,
                        &scalers.at(normalizer), calibrations[normalizer].at(element));
                    if (quant_stats.count > 0)
                    {
                        quantified_rows.push_back({ dataset, detector, analysis, roi_name,
                                                    element, normalizer, quant_stats });
                    }
                }
            };

            append_region("ALL", nullptr);
            for (const auto& roi : rois) append_region(roi.first, &roi.second);
        }
    }
    if (!found_analysis)
    {
        logW << "No analyzed element maps found in " << path.string() << "\n";
    }
    return found_analysis;
}

std::string normalized_dataset_name(std::string dataset)
{
    std::filesystem::path relative(dataset);
    if (relative.empty() || relative.is_absolute()) return "";
    relative = relative.lexically_normal();
    for (const auto& component : relative)
    {
        if (component == "..") return "";
    }
    std::string normalized = relative.string();
    const size_t h5_position = normalized.rfind(".h5");
    // An empty range satisfies all_of, so a name ending in a bare ".h5" - the
    // averaged file - reduces to the dataset name just like ".h5<digits>" does.
    if (h5_position != std::string::npos &&
        std::all_of(normalized.begin() + static_cast<std::ptrdiff_t>(h5_position + 3), normalized.end(),
                    [](unsigned char value) { return std::isdigit(value) != 0; }))
    {
        normalized.resize(h5_position);
    }
    return normalized;
}

} // namespace

bool generate_element_statistics(const data_struct::Analysis_Job<double>& analysis_job)
{
    const std::filesystem::path image_directory =
        std::filesystem::path(analysis_job.output_dir) / "img.dat";
    std::error_code error;
    if (!std::filesystem::is_directory(image_directory, error) || error)
    {
        logE << "Analyzed data directory does not exist: " << image_directory.string() << "\n";
        return false;
    }

    std::set<std::string> datasets;
    for (const std::string& dataset : analysis_job.dataset_files)
    {
        const std::string normalized = normalized_dataset_name(dataset);
        if (normalized.empty())
        {
            logW << "Ignoring invalid dataset path in --files: " << dataset << "\n";
        }
        else
        {
            datasets.insert(normalized);
        }
    }
    if (!analysis_job.dataset_files.empty() && datasets.empty())
    {
        logE << "No valid dataset names were supplied with --files\n";
        return false;
    }

    // With no --files selection, derive dataset names from the analyzed files
    // themselves. This also supports directories where the raw inputs have
    // been archived after analysis.
    if (datasets.empty())
    {
        const std::set<size_t> selected_detectors(analysis_job.detector_num_arr.begin(),
                                                  analysis_job.detector_num_arr.end());
        for (std::filesystem::recursive_directory_iterator iterator(image_directory, error), end;
             !error && iterator != end; iterator.increment(error))
        {
            if (!iterator->is_regular_file(error) || error) continue;
            const std::filesystem::path relative_path = iterator->path().lexically_relative(image_directory);
            const std::string relative_name = relative_path.string();
            const size_t marker = relative_name.rfind(".h5");
            // marker == 0 would leave no dataset name at all.
            if (marker == std::string::npos || marker == 0) continue;
            const std::string detector_text = relative_name.substr(marker + 3);
            // Nothing after ".h5" is the averaged file, which only counts when
            // the averaged detector was actually asked for.
            size_t detector = AVERAGED_DETECTOR;
            if (false == detector_text.empty())
            {
                if (!std::all_of(detector_text.begin(), detector_text.end(), [](unsigned char value) {
                        return std::isdigit(value) != 0;
                    })) continue;
                try
                {
                    detector = static_cast<size_t>(std::stoul(detector_text));
                }
                catch (const std::exception&)
                {
                    continue;
                }
            }
            if (selected_detectors.contains(detector)) datasets.insert(relative_name.substr(0, marker));
        }
        if (error)
        {
            logE << "Could not finish scanning analyzed data directory " << image_directory.string()
                 << ": " << error.message() << "\n";
            return false;
        }
    }

    std::vector<Csv_Row> count_rows;
    std::vector<Csv_Row> quantified_rows;
    size_t processed_files = 0;
    for (const std::string& dataset : datasets)
    {
        const RoiMap rois = load_dataset_rois(
            std::filesystem::path(analysis_job.output_dir) / "rois", dataset);
        for (size_t detector : analysis_job.detector_num_arr)
        {
            const std::filesystem::path analyzed_path =
                image_directory / (dataset + ".h5" + detector_suffix(detector));
            if (!std::filesystem::is_regular_file(analyzed_path, error) || error)
            {
                error.clear();
                continue;
            }
            logI << "Generating statistics for " << analyzed_path.string() << "\n";
            if (process_analyzed_file(analyzed_path, dataset, detector, rois,
                                      count_rows, quantified_rows))
            {
                processed_files++;
            }
        }
    }

    if (processed_files == 0)
    {
        logE << "No selected detector-specific analyzed files were found in "
             << image_directory.string() << "\n";
        return false;
    }

    const std::filesystem::path output_path =
        std::filesystem::path(analysis_job.output_dir) / "element_statistics.csv";
    std::ofstream output(output_path, std::ios::out | std::ios::trunc);
    if (!output.is_open())
    {
        logE << "Could not open statistics output " << output_path.string() << "\n";
        return false;
    }
    output.exceptions(std::ios::badbit | std::ios::failbit);
    try
    {
        output << std::setprecision(17);
        output << "# counts/s\n";
        output << "dataset,detector,analysis,roi,element,normalizer,valid_pixels,sum,mean,stddev,min,max\n";
        for (const Csv_Row& row : count_rows) write_row(output, row);
        output << "\n# ug/cm2\n";
        output << "dataset,detector,analysis,roi,element,normalizer,valid_pixels,sum,mean,stddev,min,max\n";
        for (const Csv_Row& row : quantified_rows) write_row(output, row);
        output.close();
    }
    catch (const std::ios_base::failure& exception)
    {
        logE << "Failed while writing " << output_path.string() << ": " << exception.what() << "\n";
        return false;
    }

    logI << "Saved element statistics to " << output_path.string() << "\n";
    return true;
}

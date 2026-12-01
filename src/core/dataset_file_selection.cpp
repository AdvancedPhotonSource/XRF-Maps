/***
Copyright (c) 2016, UChicago Argonne, LLC. All rights reserved.
***/

#include "core/dataset_file_selection.h"

#include <charconv>
#include <cctype>
#include <stdexcept>
#include <string_view>

namespace dataset_file_selection
{
namespace
{

constexpr std::size_t MAX_FORMAT_WIDTH = 1024;
constexpr std::size_t MAX_GENERATED_FILES = 1000000;

std::string trim(const std::string& value)
{
    const std::size_t first = value.find_first_not_of(" \t\r\n");
    if (first == std::string::npos)
    {
        return "";
    }
    const std::size_t last = value.find_last_not_of(" \t\r\n");
    return value.substr(first, last - first + 1);
}

int parse_range_endpoint(const std::string& value)
{
    const std::string endpoint = trim(value);
    if (endpoint.empty())
    {
        throw std::invalid_argument("--files-range endpoints must be integers");
    }

    int parsed = 0;
    const char* begin = endpoint.data();
    const char* end = begin + endpoint.size();
    const auto result = std::from_chars(begin, end, parsed);
    if (result.ec != std::errc() || result.ptr != end)
    {
        throw std::invalid_argument("--files-range has an invalid integer endpoint: " + endpoint);
    }
    if (parsed < 0)
    {
        throw std::invalid_argument("--files-range endpoints must not be negative");
    }
    return parsed;
}

struct Filename_Format
{
    std::string prefix;
    std::string suffix;
    std::size_t width = 0;
};

Filename_Format parse_filename_format(const std::string& filename_template)
{
    const std::size_t percent = filename_template.find('%');
    if (percent == std::string::npos)
    {
        throw std::invalid_argument(
            "--files-prefix must contain one integer placeholder (%d, %Nd, or %0Nd)");
    }
    if (filename_template.find('%', percent + 1) != std::string::npos)
    {
        throw std::invalid_argument("--files-prefix must contain exactly one integer placeholder");
    }

    std::size_t pos = percent + 1;
    if (pos < filename_template.size() && filename_template[pos] == '0')
    {
        ++pos;
    }

    const std::size_t width_begin = pos;
    while (pos < filename_template.size() &&
           std::isdigit(static_cast<unsigned char>(filename_template[pos])))
    {
        ++pos;
    }

    if (pos >= filename_template.size() || filename_template[pos] != 'd')
    {
        throw std::invalid_argument(
            "--files-prefix placeholder must be %d, %Nd, or %0Nd");
    }

    Filename_Format format;
    format.prefix = filename_template.substr(0, percent);
    format.suffix = filename_template.substr(pos + 1);

    if (width_begin != pos)
    {
        const std::string_view width_text(filename_template.data() + width_begin,
                                          pos - width_begin);
        std::size_t width = 0;
        const auto result = std::from_chars(width_text.data(),
                                            width_text.data() + width_text.size(), width);
        if (result.ec != std::errc() || result.ptr != width_text.data() + width_text.size() ||
            width == 0 || width > MAX_FORMAT_WIDTH)
        {
            throw std::invalid_argument("--files-prefix contains an invalid field width");
        }
        format.width = width;
    }
    else if (pos > percent + 1) // Reject %0d.
    {
        throw std::invalid_argument("--files-prefix contains an invalid field width");
    }

    return format;
}

std::string format_filename(const Filename_Format& format, int number)
{
    std::string digits = std::to_string(number);
    if (format.width > digits.size())
    {
        digits.insert(0, format.width - digits.size(), '0');
    }
    return format.prefix + digits + format.suffix;
}

} // namespace

std::vector<std::string> generate_filenames(const std::string& filename_template,
                                            const std::string& range)
{
    if (filename_template.empty() || filename_template.rfind("--", 0) == 0)
    {
        throw std::invalid_argument("--files-prefix requires a filename template");
    }

    const std::size_t colon = range.find(':');
    if (colon == std::string::npos || range.find(':', colon + 1) != std::string::npos)
    {
        throw std::invalid_argument("--files-range must have the form START:END");
    }

    const int start = parse_range_endpoint(range.substr(0, colon));
    const int end = parse_range_endpoint(range.substr(colon + 1));
    if (start > end)
    {
        throw std::invalid_argument("--files-range start must not exceed its end");
    }

    const std::size_t count = static_cast<std::size_t>(end - start) + 1;
    if (count > MAX_GENERATED_FILES)
    {
        throw std::invalid_argument("--files-range may generate at most " +
                                    std::to_string(MAX_GENERATED_FILES) + " files");
    }

    const Filename_Format format = parse_filename_format(filename_template);
    std::vector<std::string> filenames;
    filenames.reserve(count);
    for (std::size_t offset = 0; offset < count; ++offset)
    {
        const int number = start + static_cast<int>(offset);
        filenames.push_back(format_filename(format, number));
    }
    return filenames;
}

std::optional<std::vector<std::string>> generated_filenames_from_options(
    const Command_Line_Parser& clp)
{
    const bool has_prefix = clp.option_exists("--files-prefix");
    const bool has_range = clp.option_exists("--files-range");

    if (!has_prefix && !has_range)
    {
        return std::nullopt;
    }
    if (clp.option_exists("--files"))
    {
        throw std::invalid_argument(
            "--files cannot be combined with --files-prefix or --files-range");
    }
    if (!has_prefix || !has_range)
    {
        throw std::invalid_argument(
            "--files-prefix and --files-range must be specified together");
    }

    const std::string range = clp.get_option("--files-range");
    if (range.empty() || range.rfind("--", 0) == 0)
    {
        throw std::invalid_argument("--files-range requires START:END");
    }
    return generate_filenames(clp.get_option("--files-prefix"), range);
}

} // namespace dataset_file_selection

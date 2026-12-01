/***
Copyright (c) 2016, UChicago Argonne, LLC. All rights reserved.
***/

#ifndef DATASET_FILE_SELECTION_H
#define DATASET_FILE_SELECTION_H

#include "core/command_line_parser.h"

#include <optional>
#include <string>
#include <vector>

namespace dataset_file_selection
{

/**
 * Expand an inclusive integer range using a single integer placeholder in a
 * filename template. Supported placeholders are %d, %Nd, and %0Nd. Both width
 * forms use zero padding so that, for example, Scan_%4d.h5 expands to
 * Scan_0001.h5.
 */
std::vector<std::string> generate_filenames(const std::string& filename_template,
                                            const std::string& range);

/**
 * Return generated filenames when --files-prefix/--files-range were supplied,
 * or std::nullopt when neither option was supplied. This also validates that
 * the options are paired and are not combined with --files.
 */
std::optional<std::vector<std::string>> generated_filenames_from_options(
    const Command_Line_Parser& clp);

} // namespace dataset_file_selection

#endif

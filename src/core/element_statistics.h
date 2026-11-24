/***
Copyright (c) 2016, UChicago Argonne, LLC. All rights reserved.
***/

#ifndef ELEMENT_STATISTICS_H
#define ELEMENT_STATISTICS_H

#include "core/defines.h"
#include "data_struct/analysis_job.h"

/// Generate element_statistics.csv from the detector-specific analyzed files
/// selected by the job. Returns false when no analyzed file could be processed
/// or the output could not be written.
DLL_EXPORT bool generate_element_statistics(const data_struct::Analysis_Job<double>& analysis_job);

#endif

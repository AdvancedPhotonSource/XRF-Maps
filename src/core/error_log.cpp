/***
Copyright (c) 2026, UChicago Argonne, LLC. All rights reserved.

Copyright 2026. UChicago Argonne, LLC. This software was produced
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

/// Initial Author <2026>: Arthur Glowacki

#include "core/defines.h"

#include <algorithm>

namespace logging
{

namespace
{

// Keeping every line of a run that logs an error per pixel would be unbounded, so the
// stored list is capped while the counter is not. The summary says how many were
// dropped.
constexpr size_t MAX_STORED_ERRORS = 1000;

// Highest value used to report an error count. An exit status is truncated to & 0xFF,
// so a raw count of 256 would reach the shell as 0 and look like success. 125 rather
// than 255 keeps the count disjoint from the reserved range: 126 and 127 are the
// shell's "not executable" / "not found", and 128+N means killed by signal N. A caller
// can therefore treat 1..125 as "ran, logged this many errors" and >=126 as "died".
constexpr size_t MAX_EXIT_CODE = 125;

struct Error_Store
{
    size_t count = 0;
    std::vector<std::string> lines;
};

// One definition for the whole program: this translation unit is compiled into
// libxrf_fit, which both libxrf_io and the executable link, so errors logged anywhere
// land in this counter. The accessors below are the only way to reach it.
Error_Store& store()
{
    static Error_Store instance;
    return instance;
}

// record_error_line() is called with log_mutex() already held by ~Log_Line. The other
// accessors are called from the main thread once work has finished, but they take the
// lock too so a stray late log cannot race them.
} // namespace

//-----------------------------------------------------------------------------

void record_error_line(const std::string& line)
{
    Error_Store& s = store();
    s.count++;
    if (s.lines.size() < MAX_STORED_ERRORS)
    {
        s.lines.push_back(line);
    }
}

//-----------------------------------------------------------------------------

size_t error_count()
{
    std::lock_guard<std::mutex> lock(log_mutex());
    return store().count;
}

//-----------------------------------------------------------------------------

std::vector<std::string> error_lines()
{
    std::lock_guard<std::mutex> lock(log_mutex());
    return store().lines;
}

//-----------------------------------------------------------------------------

size_t max_stored_errors()
{
    return MAX_STORED_ERRORS;
}

//-----------------------------------------------------------------------------

void clear_errors()
{
    std::lock_guard<std::mutex> lock(log_mutex());
    store().count = 0;
    store().lines.clear();
}

//-----------------------------------------------------------------------------

int report_error_summary()
{
    size_t total = 0;
    std::vector<std::string> lines;
    {
        std::lock_guard<std::mutex> lock(log_mutex());
        total = store().count;
        lines = store().lines;
    }

    if (total == 0)
    {
        return 0;
    }

    {
        std::lock_guard<std::mutex> lock(log_mutex());
        std::cout << "\n";
        std::cout << "=-=-=-=-=-=- Error Summary: " << total
                  << (total == 1 ? " error" : " errors") << " =-=-=-=-=-=-\n";
        for (const std::string& line : lines)
        {
            // Already carries its own trailing newline from the original log call.
            std::cout << line;
        }
        if (total > lines.size())
        {
            std::cout << "... and " << (total - lines.size())
                      << " more error(s) not shown (only the first " << lines.size()
                      << " are kept).\n";
        }
        std::cout << "=-=-=-=-=-=- End Error Summary =-=-=-=-=-=-\n";
        if (total > MAX_EXIT_CODE)
        {
            std::cout << "Exit code is capped at " << MAX_EXIT_CODE
                      << "; there were " << total << " errors.\n";
        }
        std::cout << std::flush;
    }

    return (int)std::min(total, MAX_EXIT_CODE);
}

//-----------------------------------------------------------------------------

} // namespace logging

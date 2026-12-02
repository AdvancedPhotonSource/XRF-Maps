/***
Copyright (c) 2023, UChicago Argonne, LLC. All rights reserved.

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

/// Initial Author <2023>: Arthur Glowacki



#ifndef EDF_IO_H
#define EDF_IO_H

#include <fstream>
#include <cstring>
#include <limits>

#include "data_struct/spectra_line.h"
#include "data_struct/element_info.h"
#include "data_struct/fit_parameters.h"
#include "data_struct/detector.h"

using namespace data_struct;

namespace io
{
namespace file
{
namespace edf
{
   
    // ----------------------------------------------------------------------------
    template<typename T_real>
    bool check_header_and_load(std::string filename, char** buffer, int& length, int& idx, std::map<std::string, std::string> &header_map)
    {
        if (buffer == nullptr)
        {
            logE << "Null output buffer passed while loading " << filename << "\n";
            return false;
        }

        *buffer = nullptr;
        length = 0;
        idx = 0;
        char *buf = nullptr;
        std::ifstream file_stream(filename, std::ios_base::binary);
        try
        {
            if (!file_stream.is_open())
            {
                logW << "Could not open " << filename << "\n";
                return false;
            }
            file_stream.seekg(0, std::ios_base::end);
            const std::streamoff file_length = file_stream.tellg();

            if (file_length < 256 || file_length > std::numeric_limits<int>::max())
            {
                logW << filename << ": Invalid EDF file length " << file_length << "\n";
                return false;
            }
            length = static_cast<int>(file_length);

            buf = new char[length];
            // rewind file and start reading data
            file_stream.clear();
            file_stream.seekg(0);

            file_stream.read(buf, length);
            if (file_stream.gcount() != length)
            {
                logW << filename << ": Short read while loading EDF file\n";
                delete[] buf;
                return false;
            }

            file_stream.close();
            // first byte should be '{'
            if (buf[0] != '{')
            {
                logW << "File header does not start with '{'\n";

                delete[] buf;
                return false;
            }

            std::string header = "";
            int last_i = 0;
            // find end of header '}'
            for (int i = 1; i < length; i++)
            {
                if (buf[i] == '}')
                {
                    header = std::string(buf, i + 1);
                    idx = i + 1;
                    if (idx < length && buf[idx] == '\r')
                    {
                        ++idx;
                    }
                    if (idx < length && buf[idx] == '\n')
                    {
                        ++idx;
                    }
                    break;
                }
                else if (buf[i] == '\n')
                {
                    std::string entry(buf+last_i, (i - last_i) + 1);
                    size_t e_idx = entry.find('=');
                    if (e_idx != std::string::npos)
                    {
                        std::string key = entry.substr(0, e_idx);
                        key.erase(std::remove(key.begin(), key.end(), '\n'), key.end());
                        key.erase(std::remove(key.begin(), key.end(), '\r'), key.end());
                        key.erase(std::remove(key.begin(), key.end(), ' '), key.end());
                        std::string value = entry.substr(e_idx + 1);
                        value.erase(std::remove(value.begin(), value.end(), '\n'), value.end());
                        value.erase(std::remove(value.begin(), value.end(), '\r'), value.end());
                        value.erase(std::remove(value.begin(), value.end(), ' '), value.end());
                        value.erase(std::remove(value.begin(), value.end(), ';'), value.end());
                        header_map[key] = value;
                    }
                    last_i = i+1;
                }
            }
            if (idx == 0 || idx >= length)
            {
                logW << filename << ": EDF header is not terminated or has no payload\n";
                delete[] buf;
                return false;
            }
        }
        catch (std::exception& e)
        {
            if (buf != nullptr)
            {
                delete[] buf;
            }

            if (file_stream.eof() == 0 && (file_stream.bad() || file_stream.fail()))
            {
                std::cerr << "ios Exception happened: " << e.what() << "\n"
                    << "Error bits are: "
                    << "\nfailbit: " << file_stream.fail()
                    << "\neofbit: " << file_stream.eof()
                    << "\nbadbit: " << file_stream.bad() << "\n";
            }
            return false;
        }
        *buffer = buf;
        return true;
    }

    // ----------------------------------------------------------------------------

    template<typename T_real>
    DLL_EXPORT bool load_spectra_line(std::string filename, data_struct::Spectra_Line<T_real> *spec_line)
    {
        if (spec_line == nullptr)
        {
            logE << "Null spectra line passed while loading " << filename << "\n";
            return false;
        }
        char* buffer = nullptr;
        std::map<std::string, std::string> header;
        try
        {
            int length = 0;
            int idx = 0;
            if (false == check_header_and_load<T_real>(filename, &buffer, length, idx, header))
            {
                return false;
            }

            constexpr size_t samples_per_spectrum = 2048;
            const size_t columns = spec_line->size();
            if (columns > (std::numeric_limits<size_t>::max() / samples_per_spectrum) ||
                columns * samples_per_spectrum > static_cast<size_t>(length - idx) / sizeof(int))
            {
                logW << filename << ": EDF payload is too short for " << columns << " spectra\n";
                delete[] buffer;
                return false;
            }
            for (size_t col = 0; col < columns; col++)
            {
                if ((*spec_line)[col].size() < samples_per_spectrum)
                {
                    (*spec_line)[col].resize(samples_per_spectrum);
                }
                for (size_t samp = 0; samp < samples_per_spectrum; samp++)
                {
                    int val = 0;
                    const size_t offset = (col * samples_per_spectrum + samp) * sizeof(val);
                    std::memcpy(&val, buffer + idx + offset, sizeof(val));
                    (*spec_line)[col][samp] = static_cast<T_real>(val);
                }
            }
            if (buffer != nullptr)
            {
                delete[] buffer;
            }
        }
        catch (std::exception& e)
        {
            if (buffer != nullptr)
            {
                delete[] buffer;
            }
            logE << e.what() << "\n";
            return false;
        }

        return true;
    }

    // ----------------------------------------------------------------------------
   
    template<typename T_real>
    DLL_EXPORT bool load_spectra_line_meta(std::string filename, int detector_num, int row, data_struct::Spectra_Line<T_real>* spec_line, std::shared_ptr<data_struct::Scaler_Map<T_real>> &dead_time_map, std::shared_ptr<data_struct::Scaler_Map<T_real>>& output_map)
    {
        if (spec_line == nullptr || dead_time_map == nullptr || output_map == nullptr || row < 0 ||
            row >= dead_time_map->values.rows() || row >= output_map->values.rows())
        {
            logE << "Invalid output storage passed while loading " << filename << "\n";
            return false;
        }
        char* buffer = nullptr;
        std::map<std::string, std::string> header;
        try
        {
            int length = 0;
            int idx = 0;
            if (false == check_header_and_load<T_real>(filename, &buffer, length, idx, header))
            {
                return false;
            }

            const size_t num_vals = static_cast<size_t>(length - idx) / sizeof(double);
            size_t col = 0;
            for (size_t i = 0; i + 5 < num_vals; i += 6)
            {
                //  chnum output icr ocr livetime deadtime
                double values[6] = {};
                std::memcpy(values, buffer + idx + i * sizeof(double), sizeof(values));
                const double det = values[0];
                const double output = values[1];
                const double icr = values[2];
                const double ocr = values[3];
                double livetime = values[4];
                const double deadtime = values[5];

                livetime = livetime * .001; // convret to seconds 

                if (detector_num == (int)det)
                {
                    if (col >= spec_line->size() || col >= static_cast<size_t>(dead_time_map->values.cols()) ||
                        col >= static_cast<size_t>(output_map->values.cols()))
                    {
                        logW << filename << ": More metadata columns than allocated output storage\n";
                        delete[] buffer;
                        return false;
                    }
                    output_map->values(row, col) = static_cast<T_real>(output);
                    dead_time_map->values(row, col) = static_cast<T_real>(deadtime);
                    (*spec_line)[col].elapsed_livetime(static_cast<T_real>(livetime));
                    (*spec_line)[col].elapsed_realtime(static_cast<T_real>(livetime));
                    (*spec_line)[col].input_counts(static_cast<T_real>(icr));
                    (*spec_line)[col].output_counts(static_cast<T_real>(ocr));
                    col++;
                }
            }

            if (buffer != nullptr)
            {
                delete[] buffer;
            }
        }
        catch (std::exception& e)
        {
            if (buffer != nullptr)
            {
                delete[] buffer;
            }
            logE << e.what() << "\n";
            return false;
        }

        return true;
    }

    // ----------------------------------------------------------------------------

    template<typename T_real>
    DLL_EXPORT bool load_scaler(std::string filename, std::shared_ptr<data_struct::Scaler_Map<T_real>> &scaler_map)
    {
        if (scaler_map == nullptr)
        {
            logE << "Null scaler map passed while loading " << filename << "\n";
            return false;
        }
        char* buffer = nullptr;
        std::map<std::string, std::string> header;
        try
        {
            int length = 0;
            int idx = 0;
            if (false == check_header_and_load<T_real>(filename, &buffer, length, idx, header))
            {
                return false;
            }

            const size_t rows = static_cast<size_t>(scaler_map->values.rows());
            const size_t cols = static_cast<size_t>(scaler_map->values.cols());
            if (cols > 0 && rows > std::numeric_limits<size_t>::max() / cols)
            {
                delete[] buffer;
                return false;
            }
            const size_t value_count = rows * cols;
            if (value_count > static_cast<size_t>(length - idx) / sizeof(float))
            {
                logW << filename << ": EDF scaler payload is too short\n";
                delete[] buffer;
                return false;
            }
            for (int col = 0; col < scaler_map->values.cols(); col++)
            {
                for (int row = 0; row < scaler_map->values.rows(); row++)
                {
                    float val = 0;
                    const size_t value_idx = static_cast<size_t>(col) * rows + static_cast<size_t>(row);
                    std::memcpy(&val, buffer + idx + value_idx * sizeof(val), sizeof(val));
                    scaler_map->values(row, col) = static_cast<T_real>(val);
                }
            }

            if (buffer != nullptr)
            {
                delete[] buffer;
            }
        }
        catch (std::exception& e)
        {
            if (buffer != nullptr)
            {
                delete[] buffer;
            }
            logE << e.what() << "\n";
            return false;
        }

        return true;
    }
    
    // ----------------------------------------------------------------------------
    // ----------------------------------------------------------------------------

}// end namespace edf
}// end namespace file
}// end namespace io

#endif // EDF_IO_H

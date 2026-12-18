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

/// Initial Author <2017>: Arthur Glowacki



#include "integrated_spectra_source.h"

namespace workflow
{
namespace xrf
{

//-----------------------------------------------------------------------------

template<typename T_real>
Integrated_Spectra_Source<T_real>::Integrated_Spectra_Source(data_struct::Analysis_Job<T_real>* analysis_job) : Spectra_File_Source<T_real>(analysis_job)
{
    this->_cb_function = std::bind(&Integrated_Spectra_Source<T_real>::cb_load_spectra_data, this, std::placeholders::_1, std::placeholders::_2, std::placeholders::_3, std::placeholders::_4, std::placeholders::_5, std::placeholders::_6, std::placeholders::_7);
}

//-----------------------------------------------------------------------------

template<typename T_real>
Integrated_Spectra_Source<T_real>::~Integrated_Spectra_Source()
{
    _stream_block_list.clear();
}

// ----------------------------------------------------------------------------

template<typename T_real>
void Integrated_Spectra_Source<T_real>::cb_load_spectra_data(size_t row, size_t col, size_t height, size_t width, size_t detector_num, data_struct::Spectra<T_real>* spectra, [[maybe_unused]] void* user_data)
{
	if (spectra == nullptr)
	{
		logE << "File loader returned a null spectrum for row " << row
			 << ", column " << col << ", detector " << detector_num << "\n";
		return;
	}

    if(this->_output_callback_func == nullptr)
    {
        delete spectra;
        return;
    }
    //init
    if(_stream_block_list.count(detector_num) == 0)
    {
        data_struct::Stream_Block_Ptr<T_real> stream_block = std::make_shared<data_struct::Stream_Block<T_real> >(detector_num, row, col, height, width);

        if(this->_analysis_job != nullptr)
        {
            if(this->_init_fitting_routines)
            {
                this->_analysis_job->init_fit_routines(spectra->size());
            }

            data_struct::Detector<T_real>* cp = this->_analysis_job->get_detector(detector_num);
            if(this->_init_fitting_routines && cp == nullptr)
            {
                cp = this->_analysis_job->get_first_detector();
            }

            if(cp != nullptr)
            {
                stream_block->init_fitting_blocks(&(cp->fit_routines), &(cp->fit_params_override_dict.elements_to_fit));
                stream_block->model = cp->model.get();
            }
            stream_block->theta = this->_analysis_job->theta;
            stream_block->optimize_fit_params_preset = this->_analysis_job->optimize_fit_params_preset;
        }

        stream_block->spectra = new data_struct::Spectra<T_real>(spectra->size());
        stream_block->spectra->add(*spectra);
        delete spectra;
        stream_block->dataset_directory = this->_current_dataset_directory;
        stream_block->dataset_name = this->_current_dataset_name;
        _stream_block_list.insert({detector_num, stream_block});
    }
    else
    {
        data_struct::Stream_Block_Ptr<T_real> stream_block = _stream_block_list.at(detector_num);

        stream_block->spectra->add(*spectra);
        delete spectra;

        // No emit here. The gate used to be `col == width && row == height`, which never
        // fired because every caller passes zero based coordinates, so col tops out at
        // width-1 and the accumulated block was never pushed downstream. The flush now
        // happens in on_dataset_complete(), which run() calls at the real end of the scan.
    }
}

//-----------------------------------------------------------------------------

template<typename T_real>
void Integrated_Spectra_Source<T_real>::on_dataset_complete()
{
    if(this->_output_callback_func != nullptr)
    {
        for(auto& itr : _stream_block_list)
        {
            this->_output_callback_func(itr.second);
        }
    }
    _stream_block_list.clear();
}

//-----------------------------------------------------------------------------

TEMPLATE_CLASS_DLL_EXPORT Integrated_Spectra_Source<float>;
TEMPLATE_CLASS_DLL_EXPORT Integrated_Spectra_Source<double>;

} //namespace xrf
} //namespace workflow

// Unit tests for data_struct::Analysis_Job
// (src/data_struct/analysis_job.h / .cpp)
//
// Covers:
//   - the constructor's per-run option defaults
//   - get_first_detector() / get_detector() for present and absent indices, and the
//     guarantee that neither of them inserts a detector
//   - init_fit_routines(): which detectors and which routines it reaches, the energy
//     range it hands them, the first-init latch and the force flag
//   - set_optimizer() / optimizer()
//   - the fit routine enum and its string table
//   - teardown of the owned containers
//
// init_fit_routines() is driven through a recording Base_Fit_Routine stand-in so the
// test does not depend on any real fitting routine's behaviour. The detector still
// needs a concrete model because the routine is handed a reference to it, so a real
// Gaussian_Model is used for that.
//
// Self-contained: no files, no network, no reference data.

#include <gtest/gtest.h>

#include <memory>
#include <string>
#include <thread>
#include <type_traits>
#include <vector>

#include "core/defines.h"
#include "data_struct/analysis_job.h"
#include "data_struct/fit_parameters.h"
#include "fitting/models/gaussian_model.h"
#include "fitting/routines/base_fit_routine.h"

using namespace data_struct;

namespace
{

/// Records what initialize() was called with, and nothing else.
template<typename T_real>
class Recording_Fit_Routine : public fitting::routines::Base_Fit_Routine<T_real>
{
public:
    explicit Recording_Fit_Routine(std::string name = "recording") : _name(name) {}

    fitting::optimizers::OPTIMIZER_OUTCOME fit_spectra(
        const fitting::models::Base_Model<T_real>& /*model*/,
        const Spectra<T_real>* const /*spectra*/,
        const Fit_Element_Map_Dict<T_real>* const /*elements_to_fit*/,
        std::unordered_map<std::string, T_real>& /*out_counts*/) override
    {
        return fitting::optimizers::OPTIMIZER_OUTCOME::STOPPED;
    }

    std::string get_name() override { return _name; }

    void initialize(fitting::models::Base_Model<T_real>& model,
                    const Fit_Element_Map_Dict<T_real>* const elements_to_fit,
                    const struct Range energy_range,
                    ArrayTr<T_real>* custom_background) override
    {
        init_count++;
        last_range = energy_range;
        last_elements = elements_to_fit;
        last_background = custom_background;
        last_model = &model;
    }

    int init_count = 0;
    Range last_range;
    const Fit_Element_Map_Dict<T_real>* last_elements = nullptr;
    ArrayTr<T_real>* last_background = nullptr;
    fitting::models::Base_Model<T_real>* last_model = nullptr;

private:
    std::string _name;
};

/// Builds a detector with a real model and a recording routine for each requested
/// routine, and registers it on the job (as detector `num`, in detector_num_arr).
template<typename T_real>
Detector<T_real>* add_detector(Analysis_Job<T_real>& job,
                               int num,
                               const std::vector<Fitting_Routines>& routines)
{
    job.detectors_meta_data.emplace(num, Detector<T_real>((unsigned int)num));
    Detector<T_real>* det = job.get_detector(num);
    det->model = std::make_unique<fitting::models::Gaussian_Model<T_real>>();
    for (auto r : routines)
    {
        det->fit_routines[r] = std::make_unique<Recording_Fit_Routine<T_real>>();
    }
    job.detector_num_arr.push_back((size_t)num);
    return det;
}

template<typename T_real>
Recording_Fit_Routine<T_real>* recorder(Detector<T_real>* det, Fitting_Routines r)
{
    return dynamic_cast<Recording_Fit_Routine<T_real>*>(det->fit_routines.at(r).get());
}

/// Fills in the four parameters get_energy_range() reads.
template<typename T_real>
void set_energy_params(Detector<T_real>* det,
                       T_real min_e, T_real max_e, T_real offset, T_real slope)
{
    auto& fp = det->fit_params_override_dict.fit_params;
    fp.add_parameter(Fit_Param<T_real>(STR_MIN_ENERGY_TO_FIT, min_e));
    fp.add_parameter(Fit_Param<T_real>(STR_MAX_ENERGY_TO_FIT, max_e));
    fp.add_parameter(Fit_Param<T_real>(STR_ENERGY_OFFSET, offset));
    fp.add_parameter(Fit_Param<T_real>(STR_ENERGY_SLOPE, slope));
}

} // namespace

// ============================================================
// Constructor defaults
// ============================================================

TEST(AnalysisJobDefaults, BooleanOptions)
{
    Analysis_Job<double> job;
    EXPECT_FALSE(job.quick_and_dirty);
    EXPECT_FALSE(job.generate_average_h5);
    EXPECT_FALSE(job.add_v9_layout);
    EXPECT_FALSE(job.add_exchange_layout);
    EXPECT_FALSE(job.is_network_source);
    EXPECT_FALSE(job.stream_over_network);
    EXPECT_FALSE(job.export_int_fitted_to_csv);
    EXPECT_FALSE(job.add_background);
    EXPECT_TRUE(job.use_weights);   // the one that defaults on
}

TEST(AnalysisJobDefaults, StringOptions)
{
    Analysis_Job<double> job;
    EXPECT_EQ(job.command_line, "");
    EXPECT_EQ(job.dataset_directory, "");
    EXPECT_EQ(job.quantification_standard_filename, "");
    EXPECT_EQ(job.theta_pv, "");
    EXPECT_EQ(job.network_source_ip, "");
    EXPECT_EQ(job.network_source_port, "43434");
    EXPECT_EQ(job.network_stream_port, "43434");
    EXPECT_EQ(job.update_theta_str, "");
    EXPECT_EQ(job.update_us_amps_str, "");
    EXPECT_EQ(job.update_ds_amps_str, "");
    EXPECT_EQ(job.update_quant_us_amps_str, "");
    EXPECT_EQ(job.update_quant_ds_amps_str, "");
    EXPECT_EQ(job.output_dir, "");
}

TEST(AnalysisJobDefaults, NumericOptions)
{
    Analysis_Job<double> job;
    EXPECT_FLOAT_EQ(job.theta, 0.0f);
    EXPECT_EQ(job.mem_limit, -1);
    EXPECT_EQ(job.verbose, 0u);
    EXPECT_EQ(job.num_threads, (size_t)std::thread::hardware_concurrency());
}

TEST(AnalysisJobDefaults, EnumOptions)
{
    Analysis_Job<double> job;
    EXPECT_EQ(job.optimize_fit_routine, OPTIMIZE_FIT_ROUTINE::ALL_PARAMS);
    EXPECT_EQ(job.optimize_fit_params_preset,
              fitting::models::Fit_Params_Preset::BATCH_FIT_WITH_TAILS);
}

TEST(AnalysisJobDefaults, ContainersStartEmpty)
{
    Analysis_Job<double> job;
    EXPECT_TRUE(job.dataset_files.empty());
    EXPECT_TRUE(job.optimize_dataset_files.empty());
    EXPECT_TRUE(job.fitting_routines.empty());
    EXPECT_TRUE(job.detectors_meta_data.empty());
    EXPECT_TRUE(job.detector_num_arr.empty());
    EXPECT_TRUE(job.standard_element_weights.empty());
}

TEST(AnalysisJobDefaults, OptimizerIsWiredUpToTheNloptOne)
{
    Analysis_Job<double> job;
    ASSERT_NE(job.optimizer(), nullptr);
    EXPECT_FALSE(job.optimizer()->get_algorithm_list().empty());
}

TEST(AnalysisJobDefaults, FloatSpecialisation)
{
    Analysis_Job<float> job;
    EXPECT_TRUE(job.use_weights);
    ASSERT_NE(job.optimizer(), nullptr);
    EXPECT_TRUE(job.detectors_meta_data.empty());
}

TEST(AnalysisJobDefaults, IsNonCopyable)
{
    static_assert(!std::is_copy_constructible<Analysis_Job<double>>::value,
                  "Analysis_Job owns move-only detectors and must not be copyable");
    static_assert(!std::is_copy_assignable<Analysis_Job<double>>::value,
                  "Analysis_Job owns move-only detectors and must not be copyable");
    SUCCEED();
}

// ============================================================
// get_detector / get_first_detector
// ============================================================

TEST(AnalysisJobDetectors, GetDetectorOnAnEmptyJobIsNull)
{
    Analysis_Job<double> job;
    EXPECT_EQ(job.get_detector(0), nullptr);
    EXPECT_EQ(job.get_detector(-1), nullptr);
    EXPECT_EQ(job.get_first_detector(), nullptr);
}

TEST(AnalysisJobDetectors, GetDetectorDoesNotInsert)
{
    Analysis_Job<double> job;
    EXPECT_EQ(job.get_detector(7), nullptr);
    EXPECT_TRUE(job.detectors_meta_data.empty());
    EXPECT_EQ(job.get_first_detector(), nullptr);
    EXPECT_TRUE(job.detectors_meta_data.empty());
}

TEST(AnalysisJobDetectors, GetDetectorFindsTheRegisteredOne)
{
    Analysis_Job<double> job;
    job.detectors_meta_data.emplace(2, Detector<double>(2));

    Detector<double>* d = job.get_detector(2);
    ASSERT_NE(d, nullptr);
    EXPECT_EQ(d->number(), 2u);
    EXPECT_EQ(d, &(job.detectors_meta_data.at(2)));

    EXPECT_EQ(job.get_detector(0), nullptr);
    EXPECT_EQ(job.get_detector(3), nullptr);
    EXPECT_EQ(job.detectors_meta_data.size(), 1u);
}

TEST(AnalysisJobDetectors, GetFirstDetectorIsTheLowestIndex)
{
    Analysis_Job<double> job;
    job.detectors_meta_data.emplace(3, Detector<double>(3));
    job.detectors_meta_data.emplace(1, Detector<double>(1));
    job.detectors_meta_data.emplace(2, Detector<double>(2));

    Detector<double>* first = job.get_first_detector();
    ASSERT_NE(first, nullptr);
    EXPECT_EQ(first->number(), 1u);
}

TEST(AnalysisJobDetectors, NegativeDetectorIndexIsUsableAsAKey)
{
    // -1 is the "no detector suffix" convention for single-detector datasets.
    Analysis_Job<double> job;
    job.detectors_meta_data.emplace(-1, Detector<double>((unsigned int)-1));
    Detector<double>* d = job.get_detector(-1);
    ASSERT_NE(d, nullptr);
    EXPECT_EQ(job.get_first_detector(), d);
}

TEST(AnalysisJobDetectors, ReturnedPointerAliasesTheStoredDetector)
{
    Analysis_Job<double> job;
    job.detectors_meta_data.emplace(0, Detector<double>(0));
    job.get_detector(0)->incident_energy = 17.5;
    EXPECT_DOUBLE_EQ(job.detectors_meta_data.at(0).incident_energy, 17.5);
}

TEST(AnalysisJobDetectors, ClearingReleasesThem)
{
    Analysis_Job<double> job;
    add_detector<double>(job, 0, {Fitting_Routines::ROI});
    ASSERT_NE(job.get_detector(0), nullptr);

    job.detectors_meta_data.clear();
    EXPECT_EQ(job.get_detector(0), nullptr);
    EXPECT_EQ(job.get_first_detector(), nullptr);
}

// ============================================================
// init_fit_routines
// ============================================================

TEST(AnalysisJobInitRoutines, InitialisesTheSelectedRoutineOnTheSelectedDetector)
{
    Analysis_Job<double> job;
    Detector<double>* det = add_detector<double>(job, 0, {Fitting_Routines::ROI});
    set_energy_params<double>(det, 1.0, 11.0, 0.0, 0.01);
    job.fitting_routines.push_back(Fitting_Routines::ROI);

    job.init_fit_routines(2048);

    auto* rec = recorder<double>(det, Fitting_Routines::ROI);
    ASSERT_NE(rec, nullptr);
    EXPECT_EQ(rec->init_count, 1);
    EXPECT_EQ(rec->last_model, det->model.get());
    EXPECT_EQ(rec->last_elements, &(det->fit_params_override_dict.elements_to_fit));
    EXPECT_EQ(rec->last_background, nullptr);
}

TEST(AnalysisJobInitRoutines, PassesTheEnergyRangeFromTheDetectorsFitParams)
{
    Analysis_Job<double> job;
    Detector<double>* det = add_detector<double>(job, 0, {Fitting_Routines::ROI});
    // min 1 keV, max 11 keV, offset 0, slope 0.01 keV/channel => channels 100..1100
    set_energy_params<double>(det, 1.0, 11.0, 0.0, 0.01);
    job.fitting_routines.push_back(Fitting_Routines::ROI);

    job.init_fit_routines(2048);

    auto* rec = recorder<double>(det, Fitting_Routines::ROI);
    ASSERT_NE(rec, nullptr);
    EXPECT_EQ(rec->last_range.min, 100u);
    EXPECT_EQ(rec->last_range.max, 1100u);
    EXPECT_EQ(rec->last_range.count(), 1001u);
}

TEST(AnalysisJobInitRoutines, EnergyRangeIsClampedToTheSpectraSize)
{
    Analysis_Job<double> job;
    Detector<double>* det = add_detector<double>(job, 0, {Fitting_Routines::ROI});
    // max would be channel 1100, but the spectra only has 256 channels
    set_energy_params<double>(det, 1.0, 11.0, 0.0, 0.01);
    job.fitting_routines.push_back(Fitting_Routines::ROI);

    job.init_fit_routines(256);

    auto* rec = recorder<double>(det, Fitting_Routines::ROI);
    ASSERT_NE(rec, nullptr);
    EXPECT_EQ(rec->last_range.max, 255u);
}

TEST(AnalysisJobInitRoutines, CustomBackgroundIsForwarded)
{
    Analysis_Job<double> job;
    Detector<double>* det = add_detector<double>(job, 0, {Fitting_Routines::ROI});
    set_energy_params<double>(det, 1.0, 11.0, 0.0, 0.01);
    job.fitting_routines.push_back(Fitting_Routines::ROI);

    ArrayTr<double> background(2048);
    background.setZero();
    job.init_fit_routines(2048, &background);

    EXPECT_EQ(recorder<double>(det, Fitting_Routines::ROI)->last_background, &background);
}

TEST(AnalysisJobInitRoutines, OnlyRoutinesListedOnTheJobAreTouched)
{
    Analysis_Job<double> job;
    Detector<double>* det = add_detector<double>(
        job, 0, {Fitting_Routines::ROI, Fitting_Routines::NNLS, Fitting_Routines::SVD});
    set_energy_params<double>(det, 1.0, 11.0, 0.0, 0.01);
    job.fitting_routines.push_back(Fitting_Routines::ROI);
    job.fitting_routines.push_back(Fitting_Routines::NNLS);

    job.init_fit_routines(2048);

    EXPECT_EQ(recorder<double>(det, Fitting_Routines::ROI)->init_count, 1);
    EXPECT_EQ(recorder<double>(det, Fitting_Routines::NNLS)->init_count, 1);
    EXPECT_EQ(recorder<double>(det, Fitting_Routines::SVD)->init_count, 0);
}

TEST(AnalysisJobInitRoutines, RoutineRequestedButNotOnTheDetectorIsSkipped)
{
    Analysis_Job<double> job;
    Detector<double>* det = add_detector<double>(job, 0, {Fitting_Routines::ROI});
    set_energy_params<double>(det, 1.0, 11.0, 0.0, 0.01);
    job.fitting_routines.push_back(Fitting_Routines::ROI);
    job.fitting_routines.push_back(Fitting_Routines::GAUSS_MATRIX);   // never added

    EXPECT_NO_THROW(job.init_fit_routines(2048));
    EXPECT_EQ(recorder<double>(det, Fitting_Routines::ROI)->init_count, 1);
    EXPECT_EQ(det->fit_routines.size(), 1u);   // nothing was inserted
}

TEST(AnalysisJobInitRoutines, EveryListedDetectorIsVisited)
{
    Analysis_Job<double> job;
    Detector<double>* d0 = add_detector<double>(job, 0, {Fitting_Routines::ROI});
    Detector<double>* d1 = add_detector<double>(job, 1, {Fitting_Routines::ROI});
    set_energy_params<double>(d0, 1.0, 11.0, 0.0, 0.01);
    set_energy_params<double>(d1, 2.0, 6.0, 0.0, 0.01);
    job.fitting_routines.push_back(Fitting_Routines::ROI);

    job.init_fit_routines(2048);

    EXPECT_EQ(recorder<double>(d0, Fitting_Routines::ROI)->init_count, 1);
    EXPECT_EQ(recorder<double>(d1, Fitting_Routines::ROI)->init_count, 1);
    // each detector gets its own energy range
    EXPECT_EQ(recorder<double>(d0, Fitting_Routines::ROI)->last_range.min, 100u);
    EXPECT_EQ(recorder<double>(d1, Fitting_Routines::ROI)->last_range.min, 200u);
    EXPECT_EQ(recorder<double>(d1, Fitting_Routines::ROI)->last_range.max, 600u);
}

TEST(AnalysisJobInitRoutines, DetectorNotInTheNumberListIsNotInitialised)
{
    Analysis_Job<double> job;
    Detector<double>* d0 = add_detector<double>(job, 0, {Fitting_Routines::ROI});
    Detector<double>* d1 = add_detector<double>(job, 1, {Fitting_Routines::ROI});
    set_energy_params<double>(d0, 1.0, 11.0, 0.0, 0.01);
    set_energy_params<double>(d1, 1.0, 11.0, 0.0, 0.01);
    job.fitting_routines.push_back(Fitting_Routines::ROI);

    job.detector_num_arr.clear();
    job.detector_num_arr.push_back(1);

    job.init_fit_routines(2048);

    EXPECT_EQ(recorder<double>(d0, Fitting_Routines::ROI)->init_count, 0);
    EXPECT_EQ(recorder<double>(d1, Fitting_Routines::ROI)->init_count, 1);
}

TEST(AnalysisJobInitRoutines, UnknownDetectorNumberDoesNotInsertAJunkDetector)
{
    // Regression guard: using detectors_meta_data[] here would default-insert a
    // Detector with number -1 and a null model, and every later null check would
    // then pass on that junk entry.
    Analysis_Job<double> job;
    job.fitting_routines.push_back(Fitting_Routines::ROI);
    job.detector_num_arr.push_back(5);   // no detector 5 was ever added

    EXPECT_NO_THROW(job.init_fit_routines(2048));
    EXPECT_TRUE(job.detectors_meta_data.empty());
    EXPECT_EQ(job.get_detector(5), nullptr);
}

TEST(AnalysisJobInitRoutines, SecondCallIsLatchedOffUnlessForced)
{
    Analysis_Job<double> job;
    Detector<double>* det = add_detector<double>(job, 0, {Fitting_Routines::ROI});
    set_energy_params<double>(det, 1.0, 11.0, 0.0, 0.01);
    job.fitting_routines.push_back(Fitting_Routines::ROI);

    job.init_fit_routines(2048);
    EXPECT_EQ(recorder<double>(det, Fitting_Routines::ROI)->init_count, 1);

    job.init_fit_routines(2048);
    EXPECT_EQ(recorder<double>(det, Fitting_Routines::ROI)->init_count, 1);

    // even a different sample size does not re-run it on its own
    job.init_fit_routines(4096);
    EXPECT_EQ(recorder<double>(det, Fitting_Routines::ROI)->init_count, 1);
}

TEST(AnalysisJobInitRoutines, ForceReinitialises)
{
    Analysis_Job<double> job;
    Detector<double>* det = add_detector<double>(job, 0, {Fitting_Routines::ROI});
    set_energy_params<double>(det, 1.0, 11.0, 0.0, 0.01);
    job.fitting_routines.push_back(Fitting_Routines::ROI);

    job.init_fit_routines(2048);
    job.init_fit_routines(512, nullptr, true);

    auto* rec = recorder<double>(det, Fitting_Routines::ROI);
    EXPECT_EQ(rec->init_count, 2);
    EXPECT_EQ(rec->last_range.max, 511u);   // the forced call's size won
}

TEST(AnalysisJobInitRoutines, ForceOnTheVeryFirstCallStillRunsOnce)
{
    Analysis_Job<double> job;
    Detector<double>* det = add_detector<double>(job, 0, {Fitting_Routines::ROI});
    set_energy_params<double>(det, 1.0, 11.0, 0.0, 0.01);
    job.fitting_routines.push_back(Fitting_Routines::ROI);

    job.init_fit_routines(2048, nullptr, true);
    EXPECT_EQ(recorder<double>(det, Fitting_Routines::ROI)->init_count, 1);
}

TEST(AnalysisJobInitRoutines, NoRoutinesOnTheJobIsAQuietNoOp)
{
    Analysis_Job<double> job;
    Detector<double>* det = add_detector<double>(job, 0, {Fitting_Routines::ROI});
    set_energy_params<double>(det, 1.0, 11.0, 0.0, 0.01);

    EXPECT_NO_THROW(job.init_fit_routines(2048));
    EXPECT_EQ(recorder<double>(det, Fitting_Routines::ROI)->init_count, 0);
}

TEST(AnalysisJobInitRoutines, EmptyJobIsAQuietNoOp)
{
    Analysis_Job<double> job;
    EXPECT_NO_THROW(job.init_fit_routines(2048));
    EXPECT_TRUE(job.detectors_meta_data.empty());
}

TEST(AnalysisJobInitRoutines, FloatSpecialisation)
{
    Analysis_Job<float> job;
    Detector<float>* det = add_detector<float>(job, 0, {Fitting_Routines::ROI});
    set_energy_params<float>(det, 1.0f, 11.0f, 0.0f, 0.01f);
    job.fitting_routines.push_back(Fitting_Routines::ROI);

    job.init_fit_routines(2048);
    EXPECT_EQ(recorder<float>(det, Fitting_Routines::ROI)->init_count, 1);
}

// ============================================================
// set_optimizer
// ============================================================

TEST(AnalysisJobOptimizer, OptimizerPointerIsStable)
{
    Analysis_Job<double> job;
    auto* before = job.optimizer();
    job.set_optimizer("LN_SBPLX");
    EXPECT_EQ(job.optimizer(), before);
}

TEST(AnalysisJobOptimizer, EveryAdvertisedAlgorithmIsAccepted)
{
    Analysis_Job<double> job;
    auto algos = job.optimizer()->get_algorithm_list();
    ASSERT_FALSE(algos.empty());
    for (const auto& name : algos)
    {
        EXPECT_TRUE(job.optimizer()->set_algorithm(name)) << name;
        EXPECT_NO_THROW(job.set_optimizer(name));
    }
}

TEST(AnalysisJobOptimizer, NameIsUppercasedBeforeLookup)
{
    Analysis_Job<double> job;
    // the raw lookup is case sensitive ...
    EXPECT_FALSE(job.optimizer()->set_algorithm("ln_sbplx"));
    EXPECT_TRUE(job.optimizer()->set_algorithm("LN_SBPLX"));
    // ... and set_optimizer() upper-cases for the caller
    EXPECT_NO_THROW(job.set_optimizer("ln_sbplx"));
    EXPECT_NO_THROW(job.set_optimizer("Ln_BoByQa"));
}

TEST(AnalysisJobOptimizer, UnknownNameFallsBackWithoutThrowing)
{
    Analysis_Job<double> job;
    EXPECT_NO_THROW(job.set_optimizer("not_an_algorithm"));
    EXPECT_NO_THROW(job.set_optimizer(""));
    EXPECT_NE(job.optimizer(), nullptr);
}

// ============================================================
// Fitting_Routines enum / string table
// ============================================================

TEST(FittingRoutinesEnum, ValuesAreDistinctPowersOfTwo)
{
    EXPECT_EQ((int)Fitting_Routines::ROI, 1);
    EXPECT_EQ((int)Fitting_Routines::GAUSS_TAILS, 2);
    EXPECT_EQ((int)Fitting_Routines::GAUSS_MATRIX, 4);
    EXPECT_EQ((int)Fitting_Routines::SVD, 8);
    EXPECT_EQ((int)Fitting_Routines::NNLS, 16);
    EXPECT_EQ((int)Fitting_Routines::GPU_NNLS, 32);
}

TEST(FittingRoutinesEnum, StringTableCoversEveryValueUniquely)
{
    const std::vector<Fitting_Routines> all{
        Fitting_Routines::ROI, Fitting_Routines::GAUSS_TAILS,
        Fitting_Routines::GAUSS_MATRIX, Fitting_Routines::SVD,
        Fitting_Routines::NNLS, Fitting_Routines::GPU_NNLS};

    EXPECT_EQ(Fitting_Routine_To_Str.size(), all.size());
    std::vector<std::string> seen;
    for (auto r : all)
    {
        ASSERT_TRUE(Fitting_Routine_To_Str.contains(r));
        const std::string& s = Fitting_Routine_To_Str.at(r);
        EXPECT_FALSE(s.empty());
        for (const auto& prev : seen)
        {
            EXPECT_NE(prev, s);
        }
        seen.push_back(s);
    }
}

TEST(FittingRoutinesEnum, UsableAsAnUnorderedMapKey)
{
    std::unordered_map<Fitting_Routines, int> m;
    m[Fitting_Routines::ROI] = 1;
    m[Fitting_Routines::NNLS] = 2;
    EXPECT_EQ(m.at(Fitting_Routines::ROI), 1);
    EXPECT_EQ(m.at(Fitting_Routines::NNLS), 2);
    EXPECT_FALSE(m.contains(Fitting_Routines::SVD));
}

// ============================================================
// Job level bookkeeping
// ============================================================

TEST(AnalysisJobState, FittingRoutinesListIsOrderedAndMutable)
{
    Analysis_Job<double> job;
    job.fitting_routines.push_back(Fitting_Routines::NNLS);
    job.fitting_routines.push_back(Fitting_Routines::ROI);
    ASSERT_EQ(job.fitting_routines.size(), 2u);
    EXPECT_EQ(job.fitting_routines[0], Fitting_Routines::NNLS);
    EXPECT_EQ(job.fitting_routines[1], Fitting_Routines::ROI);

    job.fitting_routines.clear();
    EXPECT_TRUE(job.fitting_routines.empty());
}

TEST(AnalysisJobState, StandardElementWeightsAreCarried)
{
    Analysis_Job<double> job;
    std::vector<std::string> names{"Fe", "Cu"};
    std::vector<double> weights{1.0, 2.0};
    job.standard_element_weights.emplace_back("axo.mda", names, weights);

    ASSERT_EQ(job.standard_element_weights.size(), 1u);
    EXPECT_EQ(job.standard_element_weights[0].standard_filename, "axo.mda");
    EXPECT_DOUBLE_EQ(job.standard_element_weights[0].element_standard_weights.at("Cu"), 2.0);
}

TEST(AnalysisJobState, DatasetFileListsAreIndependent)
{
    Analysis_Job<double> job;
    job.dataset_files.push_back("a.mda");
    job.optimize_dataset_files.push_back("b.mda");
    EXPECT_EQ(job.dataset_files.size(), 1u);
    EXPECT_EQ(job.optimize_dataset_files.size(), 1u);
    EXPECT_NE(job.dataset_files[0], job.optimize_dataset_files[0]);
}

TEST(AnalysisJobState, DestructionReleasesEverythingItOwns)
{
    // The detectors own their routines and model; destroying the job must not leave
    // anything behind. Run it in a scope so asan/ubsan builds see the teardown.
    {
        Analysis_Job<double> job;
        Detector<double>* d0 =
            add_detector<double>(job, 0, {Fitting_Routines::ROI, Fitting_Routines::NNLS});
        Detector<double>* d1 = add_detector<double>(job, 1, {Fitting_Routines::ROI});
        set_energy_params<double>(d0, 1.0, 11.0, 0.0, 0.01);
        set_energy_params<double>(d1, 1.0, 11.0, 0.0, 0.01);
        job.fitting_routines.push_back(Fitting_Routines::ROI);
        job.dataset_files.push_back("a.mda");
        job.init_fit_routines(2048);
    }
    SUCCEED();
}

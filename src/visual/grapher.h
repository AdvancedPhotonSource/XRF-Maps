/***

Copyright (c) 2016 Arthur Glowacki

This software is provided 'as-is', without any express or implied
warranty. In no event will the authors be held liable for any damages
arising from the use of this software.

Permission is granted to anyone to use this software for any purpose,
including commercial applications, and to alter it and redistribute it
freely, subject to the following restrictions:

   1. The origin of this software must not be misrepresented; you must not
   claim that you wrote the original software. If you use this software
   in a product, an acknowledgment in the product documentation would be
   appreciated but is not required.

   2. Altered source versions must be plainly marked as such, and must not be
   misrepresented as being the original software.

   3. This notice may not be removed or altered from any source
   distribution.

***/


#include <algorithm>
#include "core/defines.h"
#include "data_struct/spectra.h"
#include "data_struct/detector.h"

#include <QtCharts/QChartView>
#include <QtCharts/QLineSeries>
#include <QtCharts/QScatterSeries>
#include <QtCharts/QCategoryAxis>
#include <QtCharts/QLogValueAxis>
#include <QtCharts/QValueAxis>
#include <QApplication>
#include <QCoreApplication>
#include <QThread>
#include <QtCharts/QLineSeries>
#include <QtCharts/QBarSet>
#include <QtCharts/QScatterSeries>
#include <utility>
#include <memory>
#include <map>

using namespace data_struct;

namespace visual
{

namespace detail
{

// Qt's chart layout and rich-text machinery are GUI-thread only and keep shared
// global state (the HTML/CSS parser, and ChartPresenter's scratch text item used
// to measure legend and axis labels). Building or rendering a chart on a worker
// thread races with any rich-text work happening on the GUI thread - uProbeX
// appends HTML to its log widget continuously while a fit runs - and faults
// inside QTextDocument layout with a null root frame.
//
// The render therefore has to happen on the GUI thread. It must NOT block the
// caller while it does. A fit worker holds the HDF5 mutex for its whole job, and
// GUI-thread code blocks on that mutex, on thread-pool futures, and on
// QThread::wait() from widget destructors. Blocking here closes a cycle - worker
// waits on the GUI event loop, GUI waits on the worker - whose only exit is a
// force quit.
//
// So the caller posts the work and returns immediately. Every plot function
// below copies what it needs into a self-contained snapshot first, because the
// originals (Detector, Element_Quant, the fit arrays) are freed as soon as the
// fit moves on. A plot still queued when the app exits is simply never drawn.
//
// With no QCoreApplication (plain console use) there is no GUI thread to hop to,
// so the callable runs inline exactly as before.
template<typename Func>
void post_to_gui_thread(Func&& func)
{
    QCoreApplication* app = QCoreApplication::instance();
    if (app == nullptr || QThread::currentThread() == app->thread())
    {
        func();
        return;
    }
    if (false == QMetaObject::invokeMethod(app, std::forward<Func>(func), Qt::QueuedConnection))
    {
        logE << "Could not post plot render to the GUI thread; skipping plot.\n";
    }
}

} // namespace detail

// ----------------------------------------------------------------------------

template<typename T_real>
DLL_EXPORT void SavePlotSpectras_impl(std::string path,
                      const data_struct::ArrayTr<T_real>* const energy,
                      const data_struct::ArrayTr<T_real>* const spectra,
                      const data_struct::ArrayTr<T_real>* const model,
                      const data_struct::ArrayTr<T_real>* const background,
                      bool log_them)
{
    if (spectra == nullptr || model == nullptr || background == nullptr)
    {
        logW << "Cannot save spectra plot " << path << ": a required array is null.\n";
        return;
    }

    Eigen::Index plot_size = std::min(spectra->size(), std::min(model->size(), background->size()));
    if (energy != nullptr)
    {
        plot_size = std::min(plot_size, energy->size());
    }
    if (plot_size <= 0)
    {
        logW << "Cannot save spectra plot " << path << ": no samples are available.\n";
        return;
    }

    QLogValueAxis* axisYLog10 = new QLogValueAxis();
    axisYLog10->setTitleText("Counts Log10");
    axisYLog10->setLabelFormat("%.1e");
    //axisYLog10->setRange(1.0, 10000.0);
    axisYLog10->setBase(10.0);

    QValueAxis* axisX = new QValueAxis();
    axisX->setTitleText("Energy (keV)");
    axisX->setLabelFormat("%0.1f");
    axisX->setTruncateLabels(false);
    axisX->setTickAnchor(0.0);
    axisX->setTickInterval(1.0);
    axisX->setTickType(QValueAxis::TicksDynamic);
    axisX->setTruncateLabels(false);
    if(energy != nullptr)
    {
        axisX->setTickAnchor((*energy)[0]);
    }

    QValueAxis* axisY = new QValueAxis();
    axisY->setTitleText("Counts");
    axisY->setLabelFormat("%i");
    //axisY->setTickCount(series->count());

    QChartView* chartView = new QChartView();
    chartView->setRenderHint(QPainter::Antialiasing);
    chartView->resize(1920, 1080);

    QChart* chart = chartView->chart();
    chart->addAxis(axisX, Qt::AlignBottom);

    if (log_them)
    {
        chart->addAxis(axisYLog10, Qt::AlignLeft);
    }
    else
    {
        chart->addAxis(axisY, Qt::AlignLeft);
    }

    QLineSeries* series_spectra = new QLineSeries();
    QLineSeries* series_model = new QLineSeries();
    QLineSeries* series_background = new QLineSeries();

    series_spectra->setName("Integrated Spectra");
    series_spectra->setColor(QColor(Qt::green));
    series_model->setName("Model Spectra");
    series_model->setColor(QColor(Qt::red));
    series_background->setName("Background");
    series_background->setColor(QColor(Qt::blue));

    for (Eigen::Index i = 0; i < plot_size; i++)
    {

        float val_spec = (*spectra)[i];
        float val_mod = (*model)[i];
        float val_back = (*background)[i];

        bool isFine = std::isfinite(val_spec);
        if (false == isFine || val_spec <= 0.0f)
        {
            val_spec = 1.0;
        }
        isFine = std::isfinite(val_mod);
        if (false == isFine || val_mod <= 0.0f)
        {
            val_mod = 1.0;
        }
        isFine = std::isfinite(val_back);
        if (false == isFine || val_back <= 0.0f)
        {
            val_back = 1.0;
        }

        if (energy != nullptr)
        {
            series_spectra->append((*energy)[i], val_spec);
            series_model->append((*energy)[i], val_mod);
            series_background->append((*energy)[i], val_back);
        }
        else
        {
            series_spectra->append(i, val_spec);
            series_model->append(i, val_mod);
            series_background->append(i, val_back);
        }
    }

    chart->addSeries(series_spectra);
    chart->addSeries(series_model);
    chart->addSeries(series_background);

    series_spectra->attachAxis(axisX);
    series_model->attachAxis(axisX);
    series_background->attachAxis(axisX);


    if (log_them)
    {
        series_spectra->attachAxis(axisYLog10);
        series_model->attachAxis(axisYLog10);
        series_background->attachAxis(axisYLog10);
    }
    else
    {
        series_spectra->attachAxis(axisY);
        series_model->attachAxis(axisY);
        series_background->attachAxis(axisY);
    }

    QPixmap pix = chartView->grab();
    QPainter painter(&pix);
    int h = 1080;
    int w = 1920;
    int x = 0;
    int y = 0;
    painter.drawPixmap(x, y, w, h, pix);

    painter.end();
    if (false == pix.save(QString(path.c_str()), "png"))
    {
        logE << "Failed to save " << path << "\n";
    }
    

    //delete axisYLog10;
    //delete axisX; 
    //delete axisY;
    delete chartView;
}
// ----------------------------------------------------------------------------

template<typename T_real>
DLL_EXPORT void SavePlotSpectras(std::string path,
                      const data_struct::ArrayTr<T_real>* const energy,
                      const data_struct::ArrayTr<T_real>* const spectra,
                      const data_struct::ArrayTr<T_real>* const model,
                      const data_struct::ArrayTr<T_real>* const background,
                      bool log_them)
{
    if (spectra == nullptr || model == nullptr || background == nullptr)
    {
        logW << "Cannot save spectra plot " << path << ": a required array is null.\n";
        return;
    }

    // Copied, not referenced: the render runs later, on the GUI thread, after the
    // fit that owns these arrays has moved on.
    struct Snapshot
    {
        std::string path;
        bool has_energy = false;
        data_struct::ArrayTr<T_real> energy;
        data_struct::ArrayTr<T_real> spectra;
        data_struct::ArrayTr<T_real> model;
        data_struct::ArrayTr<T_real> background;
        bool log_them = false;
    };

    auto snap = std::make_shared<Snapshot>();
    snap->path = std::move(path);
    snap->has_energy = (energy != nullptr);
    if (snap->has_energy)
    {
        snap->energy = *energy;
    }
    snap->spectra = *spectra;
    snap->model = *model;
    snap->background = *background;
    snap->log_them = log_them;

    detail::post_to_gui_thread([snap]()
    {
        SavePlotSpectras_impl(snap->path,
                              snap->has_energy ? &snap->energy : nullptr,
                              &snap->spectra,
                              &snap->model,
                              &snap->background,
                              snap->log_them);
    });
}
// ----------------------------------------------------------------------------

template<typename T_real>
DLL_EXPORT void SavePlotSpectrasFromConsole(std::string path,
    const data_struct::ArrayTr<T_real>* const energy,
    const data_struct::ArrayTr<T_real>* const spectra,
    const data_struct::ArrayTr<T_real>* const model,
    const data_struct::ArrayTr<T_real>* const background,
    bool log_them)
{
    if (QCoreApplication::startingUp())
    {
        int argc = 0;
        char** argv = nullptr;
        QApplication app(argc, argv);
        SavePlotSpectras(path, energy, spectra, model, background, log_them);
    }
    else
    {
        SavePlotSpectras(path, energy, spectra, model, background, log_them);
    }
}
// ----------------------------------------------------------------------------

template<typename T_real>
DLL_EXPORT void find_shell_Z_offset(data_struct::Electron_Shell shell_idx, std::unordered_map<std::string, Element_Quant<T_real>*>* all_elements_with_weights, int& zstart, int& zstop)
{
    if (all_elements_with_weights == nullptr)
    {
        return;
    }

    int low = CALIBRATION_CURVE_SIZE;
    int high = 0;
    for (const auto& itr : *all_elements_with_weights)
    {
        if (itr.second == nullptr)
        {
            continue;
        }
        data_struct::Electron_Shell shell = quantification::models::get_shell_by_name(itr.first);
        if (shell == shell_idx)
        {
            if (itr.second->Z < low)
            {
                low = itr.second->Z;
            }
            if (itr.second->Z > high)
            {
                high = itr.second->Z;
            }
        }
    }
    zstart = low;
    zstop = high;
}

// ----------------------------------------------------------------------------

template<typename T_real>
DLL_EXPORT bool contains_shell(data_struct::Electron_Shell shell_idx, std::unordered_map<std::string, Element_Quant<T_real>*>* element_quants)
{
    if (element_quants == nullptr)
    {
        return false;
    }

    for (auto& itr : *element_quants)
    {
        data_struct::Electron_Shell shell = quantification::models::get_shell_by_name(itr.first);
        if (shell == shell_idx)
        {
            return true;
        }
    }
    return false;
}

// ----------------------------------------------------------------------------

template<typename T_real>
DLL_EXPORT void SavePlotCalibrationCurve_impl(std::string path,
                              const std::map<std::string, std::unordered_map<std::string, T_real> >& standard_weights,
                                std::string quantifier_scaler_name,
                                std::unordered_map<std::string, Element_Quant<T_real>*>* K_elements_with_weights,
                                std::unordered_map<std::string, Element_Quant<T_real>*>* L_elements_with_weights,
                                std::unordered_map<std::string, Element_Quant<T_real>*>* M_elements_with_weights,
                                std::unordered_map<Electron_Shell, std::vector<Element_Quant<T_real>> >* curve_quant_map,
                                //std::vector<Element_Quant<T_real>>* calibration_curve,
                              int zstart,
                              int zstop)
{
    if (K_elements_with_weights == nullptr || L_elements_with_weights == nullptr || M_elements_with_weights == nullptr || curve_quant_map == nullptr)
    {
        logW << "detector is null. Cannot save png " << path << ". \n";
        return;
    }

    if (zstart < 1 || zstop < zstart || curve_quant_map->empty())
    {
        logW << "No valid calibration-curve range. Cannot save png " << path << ".\n";
        return;
    }

    int width_res = 1920;
    int height_res = 1080;
    //index starts at 0 so subtract one so we have correct z number

    zstart = std::clamp(zstart - 1, 0, CALIBRATION_CURVE_SIZE - 1);
    zstop = std::clamp(zstop, zstart, CALIBRATION_CURVE_SIZE - 1);

    while ((zstop - zstart + 1) < 16)
    {
        if (zstart > 0)
        {
            zstart--;
        }
        if (zstop < CALIBRATION_CURVE_SIZE - 1)
        {
            zstop++;
        }
    }

    QLogValueAxis* axisYLog10 = new QLogValueAxis();
    axisYLog10->setTitleText("Log10");
    axisYLog10->setLabelFormat("%.1e");
    axisYLog10->setBase(10.0);

    //QValueAxis *axisY = new QValueAxis();


    QChartView* chartView = new QChartView();
    chartView->setRenderHint(QPainter::Antialiasing);
    chartView->resize(width_res, height_res);

    QCategoryAxis* axisX = new QCategoryAxis();

    QChart* chart = chartView->chart();
    chart->addAxis(axisYLog10, Qt::AlignLeft);
    chart->addAxis(axisX, Qt::AlignBottom);
    //chart->addAxis(axisY, Qt::AlignLeft);
    chart->setTitle(QString::fromStdString(quantifier_scaler_name));

    std::vector< QScatterSeries*> scatter_list;

    T_real min_y = 9999999.0;
    T_real max_y = -9999999.0;
    std::map< data_struct::Electron_Shell, int> shell_list;
    for (const auto& s_itr : standard_weights)
    {
        QScatterSeries* e_series = new QScatterSeries();
        e_series->setName(QString::fromStdString(s_itr.first));

        for (const auto& itr : s_itr.second)
        {
            if (K_elements_with_weights->count(itr.first) > 0 || L_elements_with_weights->count(itr.first) > 0 || M_elements_with_weights->count(itr.first) > 0 )
            {
                data_struct::Element_Info<T_real>* element_info = data_struct::Element_Info_Map<T_real>::inst()->get_element(itr.first);
                data_struct::Electron_Shell shell = quantification::models::get_shell_by_name(itr.first);
                if (shell_list.count(shell) == 0)
                {
                    shell_list[shell] = 1;
                }

                T_real plot_val = 1.0;
                
                if (K_elements_with_weights->count(itr.first) > 0 && K_elements_with_weights->at(itr.first) != nullptr)
                {
                    plot_val = K_elements_with_weights->at(itr.first)->e_cal_ratio;
                }
                else if (L_elements_with_weights->count(itr.first) > 0 && L_elements_with_weights->at(itr.first) != nullptr)
                {
                    plot_val = L_elements_with_weights->at(itr.first)->e_cal_ratio;
                }
                else if (M_elements_with_weights->count(itr.first) > 0 && M_elements_with_weights->at(itr.first) != nullptr)
                {
                    plot_val = M_elements_with_weights->at(itr.first)->e_cal_ratio;
                }

                if (element_info != nullptr)
                {
                    if (false == std::isfinite(plot_val) || plot_val <= 0.0)
                    {
                        plot_val = 0.000001;
                    }
                    else
                    {
                        min_y = std::min(min_y, plot_val);
                        max_y = std::max(max_y, plot_val);
                    }
                    e_series->append(((element_info->number - 0.5)), plot_val);
                }
            }
        }
        scatter_list.push_back(e_series);
    }

    bool isfirst = true;

    for (const auto& sitr : shell_list)
    {
        auto curve_itr = curve_quant_map->find(sitr.first);
        auto shell_name_itr = quantification::models::Shell_To_String.find(sitr.first);
        if (curve_itr == curve_quant_map->end() || curve_itr->second.empty() ||
            shell_name_itr == quantification::models::Shell_To_String.end())
        {
            continue;
        }

        const auto& citr = curve_itr->second;
        const int curve_start = std::clamp(zstart, 0, static_cast<int>(citr.size()) - 1);
        const int curve_stop = std::clamp(zstop, curve_start, static_cast<int>(citr.size()) - 1);
        QLineSeries* series = new QLineSeries();
        series->setName(QString::fromStdString(shell_name_itr->second));
        for (int i = curve_start; i <= curve_stop; i++)
        {
            T_real val = citr[i].calib_curve_val;
            if (!std::isfinite(val) || val <= 0)
            {
                val = 0.000001;
            }
            else
            {
                min_y = std::min(min_y, val);
                max_y = std::max(max_y, val);
            }
            series->append(i, val);
            series->append(i + 1, val);
            if (isfirst)
            {
                axisX->append(QString::fromStdString(citr[i].name), i + 1);
            }
        }
        chart->addSeries(series);
        series->attachAxis(axisX);
        series->attachAxis(axisYLog10);

        isfirst = false;
    }

    
    for (auto& itr : scatter_list)
    {
        chart->addSeries(itr);
        itr->attachAxis(axisX);
        itr->attachAxis(axisYLog10);
    }

    if (!std::isfinite(min_y) || !std::isfinite(max_y) || min_y <= 0 || max_y < min_y)
    {
        min_y = static_cast<T_real>(0.000001);
        max_y = static_cast<T_real>(1.0);
    }
    T_real diff = std::abs(max_y - min_y);
    if (diff == 0)
    {
        diff = max_y;
    }
    min_y -= (min_y * .1);
    max_y += (diff * .3);
    axisYLog10->setRange(min_y, max_y);

    QPixmap pix = chartView->grab();
    QPainter painter(&pix);
    int h = height_res;
    int w = width_res;
    int x = 0;
    int y = 0;
    painter.drawPixmap(x, y, w, h, pix);

    painter.end();
    pix.save(QString(path.c_str()), "png");

    //delete axisYLog10;
    delete chartView;
    //delete axisX;
}

// ----------------------------------------------------------------------------

template<typename T_real>
DLL_EXPORT void SavePlotCalibrationCurve(std::string path,
                              Detector<T_real>* detector,
                                std::string quantifier_scaler_name,
                                std::unordered_map<std::string, Element_Quant<T_real>*>* K_elements_with_weights,
                                std::unordered_map<std::string, Element_Quant<T_real>*>* L_elements_with_weights,
                                std::unordered_map<std::string, Element_Quant<T_real>*>* M_elements_with_weights,
                                std::unordered_map<Electron_Shell, std::vector<Element_Quant<T_real>> >* curve_quant_map,
                              int zstart,
                              int zstop)
{
    if (detector == nullptr || K_elements_with_weights == nullptr || L_elements_with_weights == nullptr
        || M_elements_with_weights == nullptr || curve_quant_map == nullptr)
    {
        logW << "detector is null. Cannot save png " << path << ". \n";
        return;
    }

    // Everything the render touches is copied here. The render runs later on the
    // GUI thread, by which time the Detector and the Element_Quant vectors it
    // owns may already be gone.
    struct Snapshot
    {
        std::string path;
        std::string quantifier_scaler_name;
        std::map<std::string, std::unordered_map<std::string, T_real> > standard_weights;
        std::unordered_map<std::string, Element_Quant<T_real> > K_owned, L_owned, M_owned;
        std::unordered_map<std::string, Element_Quant<T_real>*> K_ptrs, L_ptrs, M_ptrs;
        std::unordered_map<Electron_Shell, std::vector<Element_Quant<T_real> > > curve_quant_map;
        int zstart = 0;
        int zstop = 0;
    };

    auto snap = std::make_shared<Snapshot>();
    snap->path = std::move(path);
    snap->quantifier_scaler_name = std::move(quantifier_scaler_name);
    snap->zstart = zstart;
    snap->zstop = zstop;
    snap->curve_quant_map = *curve_quant_map;

    // Detector is non-copyable and is freed when the fit ends, so take only the
    // standard names and element weights the plot actually reads.
    for (const auto& s_itr : detector->quantification_standards)
    {
        snap->standard_weights[s_itr.first] = s_itr.second.element_standard_weights;
    }

    // These Element_Quant pointers point into the detector's fitting_quant_map.
    // Copy the values and re-point at our own copies. A null entry is kept as a
    // null entry so the impl's count()/nullptr checks behave exactly as before;
    // unordered_map keeps element addresses stable, so the pointers stay valid.
    auto copy_quants = [](const std::unordered_map<std::string, Element_Quant<T_real>*>& src,
                          std::unordered_map<std::string, Element_Quant<T_real> >& owned,
                          std::unordered_map<std::string, Element_Quant<T_real>*>& ptrs)
    {
        for (const auto& itr : src)
        {
            if (itr.second != nullptr)
            {
                owned.emplace(itr.first, *(itr.second));
            }
        }
        for (const auto& itr : src)
        {
            auto owned_itr = owned.find(itr.first);
            ptrs[itr.first] = (owned_itr == owned.end()) ? nullptr : &(owned_itr->second);
        }
    };
    copy_quants(*K_elements_with_weights, snap->K_owned, snap->K_ptrs);
    copy_quants(*L_elements_with_weights, snap->L_owned, snap->L_ptrs);
    copy_quants(*M_elements_with_weights, snap->M_owned, snap->M_ptrs);

    detail::post_to_gui_thread([snap]()
    {
        SavePlotCalibrationCurve_impl(snap->path,
                                      snap->standard_weights,
                                      snap->quantifier_scaler_name,
                                      &(snap->K_ptrs),
                                      &(snap->L_ptrs),
                                      &(snap->M_ptrs),
                                      &(snap->curve_quant_map),
                                      snap->zstart,
                                      snap->zstop);
    });
}

// ----------------------------------------------------------------------------

template<typename T_real>
DLL_EXPORT void SavePlotQuantification(std::string path, Detector<T_real>* detector)
{
    if (detector == nullptr)
    {
        logW << "Detector == nullptr, can't save quantification\n";
        return;
    }

    //iterate through proc_type {roi, nnls, fitted}
    for (auto& itr1 : detector->fitting_quant_map)
    {
        //iterate through quantifier {sr_current, us_ic, ds_ic}
        for (auto& itr2 : itr1.second.quant_scaler_map)
        {

            using Element_Quant_Map = std::unordered_map<std::string, Element_Quant<T_real>*>;
            Element_Quant_Map empty_element_map;
            auto get_element_map = [&](auto& outer_map) -> Element_Quant_Map*
            {
                auto routine_itr = outer_map.find(itr1.first);
                if (routine_itr == outer_map.end())
                {
                    return &empty_element_map;
                }
                auto scaler_itr = routine_itr->second.find(itr2.first);
                if (scaler_itr == routine_itr->second.end())
                {
                    return &empty_element_map;
                }
                return &scaler_itr->second;
            };

            Element_Quant_Map* K_elements = get_element_map(detector->K_element_quants);
            Element_Quant_Map* L_elements = get_element_map(detector->L_element_quants);
            Element_Quant_Map* M_elements = get_element_map(detector->M_element_quants);

            int minZ = CALIBRATION_CURVE_SIZE;
            int maxZ = 0;
            for (const auto& shell_itr : Shells_Quant_List)
            {
                int zstart = 0;
                int zstop = CALIBRATION_CURVE_SIZE;

                if (contains_shell(shell_itr, K_elements))
                {
                    find_shell_Z_offset(shell_itr, K_elements, zstart, zstop);
                    minZ = std::min(minZ, zstart);
                    maxZ = std::max(maxZ, zstop);
                }
                if (contains_shell(shell_itr, L_elements))
                {
                    find_shell_Z_offset(shell_itr, L_elements, zstart, zstop);
                    minZ = std::min(minZ, zstart);
                    maxZ = std::max(maxZ, zstop);
                }
                if (contains_shell(shell_itr, M_elements))
                {
                    find_shell_Z_offset(shell_itr, M_elements, zstart, zstop);
                    minZ = std::min(minZ, zstart);
                    maxZ = std::max(maxZ, zstop);
                }
            }
            auto routine_name_itr = Fitting_Routine_To_Str.find(itr1.first);
            if (routine_name_itr == Fitting_Routine_To_Str.end() || minZ > maxZ)
            {
                logW << "Cannot save calibration plot: missing routine name or element range.\n";
                continue;
            }
            std::string str_path_full = path + "calib_" + routine_name_itr->second + "_" + itr2.first + "_det";
            if (detector->number() != -1)
            {
                str_path_full += std::to_string(detector->number()) + ".png";
            }
            else
            {
                str_path_full += ".png";
            }
            SavePlotCalibrationCurve(str_path_full, detector, itr2.first, K_elements, L_elements, M_elements, &(itr2.second.curve_quant_map), minZ, maxZ);
             
        }
    }
}

// ----------------------------------------------------------------------------

template<typename T_real>
DLL_EXPORT void SavePlotQuantificationFromConsole(std::string path, Detector<T_real>* detector)
{
    if (QCoreApplication::startingUp())
    {
        int argc = 0;
        char** argv = nullptr;
        QApplication app(argc, argv);
        SavePlotQuantification(path, detector);
    }
    else
    {
        SavePlotQuantification(path, detector);
    }

}
// ----------------------------------------------------------------------------

} // visual

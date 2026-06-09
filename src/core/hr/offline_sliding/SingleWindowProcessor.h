/**
 * @file SingleWindowProcessor.h
 * @brief Single-window offline processor (MATLAB offline_test_0425.m)
 *        Pipeline: Filter -> ICA -> MECG separation -> FECG extraction -> QRS detection
 */

#ifndef SINGLEWINDOWPROCESSOR_H_
#define SINGLEWINDOWPROCESSOR_H_

#pragma once

#include "core/hr/offline_sliding/config/OfflineSlidingConfig.h"
#include "core/hr/offline_sliding/qrs/FetalQrsEnhancer.h"
#include "core/hr/offline_sliding/qrs/SpikeDetector.h"
#include "core/hr/offline_sliding/qrs/SourceDeduplicator.h"
#include "core/hr/offline_sliding/qrs/QrsRrTracker.h"
#include "core/hr/offline_sliding/qrs/QrsToBpm.h"
#include "core/hr/offline_sliding/WindowDebugContext.h"

#include <Eigen/Dense>

#include <vector>
#include <string>
#include <cmath>

DEFAULT_NAMESPACE_BEGIN
namespace OfflineSliding {

// ============================================================
//  ReferenceCandidate - single candidate info
// ============================================================

/**
 * @brief Single reference candidate metadata
 *        Corresponds to one element of MATLAB cand struct array
 */
struct ReferenceCandidate
{
    int              src_idx{-1};           ///< source index (0-based)
    int              local_idx{-1};         ///< local candidate index within source
    std::vector<int> peaks;                 ///< QRS peak locations (0-based samples)
    int              n_peaks{0};            ///< number of peaks
    double           hr{0.0};              ///< instantaneous heart rate (bpm)
    double           rr_cv{0.0};           ///< RR coefficient of variation
    double           maternal_overlap{0.0}; ///< maternal overlap ratio
    double           score{0.0};           ///< composite score
};

// ============================================================
//  SingleWindowResult - output of SingleWindowProcessor
// ============================================================

/**
 * @brief Single window processing result
 */
struct SingleWindowResult
{
    // ---------- step-by-step matrices for MATLAB alignment ----------
    Eigen::MatrixXd  X;                    ///< stage1: FecgImpArtCanc output
    Eigen::MatrixXd  Xd;                   ///< stage1: FecgDetrFilt output
    Eigen::MatrixXd  Xf;                   ///< stage1: FecgNotchFilt output
    Eigen::MatrixXd  Se;                   ///< stage2: FecgICAm output
    Eigen::MatrixXd  Xr;                   ///< stage2: FecgQRSmCanc output
    Eigen::MatrixXd  z;                    ///< stage3: yanchibaihua3 output
    Eigen::MatrixXd  Qf;                   ///< stage3: whitening matrix
    Eigen::MatrixXd  wf;                   ///< stage4: FecgICAf output wf
    Eigen::MatrixXd  yc;                   ///< stage5: deduplicated sources
    Eigen::MatrixXd  refer;                ///< stage6: reference matrix before cfICA

    Eigen::MatrixXd  Xm;                   ///< maternal signal matrix
    Eigen::MatrixXd  Ser;                  ///< ICA separated sources [n_src x N]
    std::vector<int> qrscf;                ///< final fetal QRS positions (0-based)
    std::vector<int> qrscf_raw;            ///< FecgQRSfDet output after sec->sample conversion, before clean
    std::vector<int> qrscf_after_clean;    ///< after CleanQrsByRr, before RR tracking
    Eigen::MatrixXd  yt1;                  ///< cfICA output [n_refer x N]

    // ---------- maternal outputs ----------
    std::vector<int> qrsM;                  ///< maternal QRS positions (0-based, window-local)
    Eigen::VectorXd  mecg_src;             ///< single-channel maternal ICA source [N x 1]

    // ---------- debug / intermediate info ----------
    int    fs{0};
    int    yc_count{0};                     ///< deduplicated source count
    int    refer_count{0};                  ///< reference signal count before cfICA
    int    qrsM_count{0};                   ///< maternal QRS count
    int    qrscf_count{0};                  ///< final fetal QRS count
    double hr_med{0.0};                     ///< median heart rate (bpm)
    double hr_iqr{0.0};                     ///< heart rate IQR

    std::vector<double> stage_times;        ///< per-stage elapsed time (seconds)
    std::vector<std::string> stage_names;   ///< per-stage name
    double total_time{0.0};                 ///< total elapsed time (seconds)
};

// ============================================================
//  External function forward declarations
//  TODO: Replace with proper #include when integrating
// ============================================================

// ============================================================
//  SingleWindowProcessor
// ============================================================

/**
 * @brief Single-window offline signal processor
 *
 * Data flow:
 *   Input ECG -> FecgImpArtCanc -> FecgDetrFilt -> FecgNotchFilt
 *   -> FecgICAm -> FecgQRSmDet -> FecgQRSmCanc -> Yanchibaihua3 -> FecgICAf
 *   -> SourceDeduplicator -> BuildReferenceCandidates -> PruneGlobalCandidates
 *   -> BuildReferFromCandidates -> cfICA -> FecgQRSfDet -> CleanQrsByRr
 *   -> QrsRrTracker::Refine -> Output
 */
class SingleWindowProcessor
{
public:
    SingleWindowProcessor() = default;
    ~SingleWindowProcessor() = default;

    /**
     * @brief Execute single-window processing pipeline
     * @param ecg  Multi-channel ECG matrix [n_ch x N]
     * @param fs   Sampling rate (Hz)
     * @return SingleWindowResult
     */
    
    SingleWindowResult Process(const Eigen::MatrixXd& ecg, int fs);
    SingleWindowResult Process(const Eigen::MatrixXd& ecg,
                           int fs,
                           const WindowDebugContext& debug_ctx);
    // SingleWindowResult SingleWindowProcessor::Process(const Eigen::MatrixXd& ecg, int fs)
    // {
    //     WindowDebugContext ctx;
    //     return Process(ecg, fs, ctx);
    // }

private:
    // ============================================================
    //  Internal helpers - correspond to MATLAB local sub-functions
    // ============================================================

    /**
     * @brief Build reference candidate list
     *        Calls SpikeDetector + FetalQrsEnhancer per deduplicated source,
     *        filters and scores candidates.
     */
    std::vector<ReferenceCandidate> BuildReferenceCandidates(
        const Eigen::MatrixXd& yc,
        const std::vector<int>& qrs_m,
        int fs,
        int sig_len);

    /**
     * @brief Global candidate pruning - sort by score, remove high-overlap duplicates
     */
    std::vector<ReferenceCandidate> PruneGlobalCandidates(
        const std::vector<ReferenceCandidate>& candidates);

    /**
     * @brief Generate reference signal matrix from candidates
     * @return [n_cand x sig_len], 1 near peaks, 0 elsewhere
     */
    Eigen::MatrixXd BuildReferFromCandidates(
        const std::vector<ReferenceCandidate>& candidates,
        int sig_len);

    /**
     * @brief Clean QRS by minimum RR interval
     */
    static std::vector<int> CleanQrsByRr(const std::vector<int>& qrs_in,
                                         int fs,
                                         int min_rr = -1);

    // -------- scoring helpers --------

    static double ComputeMaternalOverlap(const std::vector<int>& peaks,
                                         const std::vector<int>& qrs_m,
                                         int tol);

    static double ComputePeakTrainOverlap(const std::vector<int>& p1,
                                          const std::vector<int>& p2,
                                          int tol);
};

} // namespace OfflineSliding
DEFAULT_NAMESPACE_END

#endif // SINGLEWINDOWPROCESSOR_H_
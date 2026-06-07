#ifndef OFFLINESLIDINGCONFIG_H_
#define OFFLINESLIDINGCONFIG_H_

#pragma once

#include "core/common/constant.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>

DEFAULT_NAMESPACE_BEGIN
namespace OfflineSliding {

/**
 * @brief Offline sliding window config (corresponds to MATLAB init_lowfs_config.m)
 *
 * Supports 250 / 500 / 1000 Hz sampling rates.
 * All fs-dependent parameters are computed in Init(fs).
 */
class OfflineSlidingConfig
{
public:
    ~OfflineSlidingConfig() = default;

    static OfflineSlidingConfig& GetInstance();

    /**
     * @brief Initialize all fs-dependent parameters
     * @param fs Sampling rate (Hz), e.g. 250 / 500 / 1000
     */
    void Init(int fs);

    void CheckIsInit();

    // ======================== Getters ========================

    // -------- basic --------
    int GetFs() const { return fs_; }

    // -------- physiological range (bpm) --------
    static constexpr int GetHrMin()    { return kHrMin; }
    static constexpr int GetHrMax()    { return kHrMax; }
    static constexpr int GetHrCenter() { return kHrCenter; }

    // -------- dis_spike --------
    double GetDisSpikeCorrTh()  const { return kDisSpikeCorrTh; }
    int    GetDisSpikeTrimWin() const { return dis_spike_trim_win_; }

    // -------- low-fs QRS enhancement --------
    int GetQrsBandLow()  const { return kQrsBandLow; }
    int GetQrsBandHigh() const { return qrs_band_high_; }
    int GetMwiWin()      const { return mwi_win_; }

    // -------- peak detection --------
    int GetMinPeakDist()    const { return min_peak_dist_; }
    int GetMaxPeakDist()    const { return max_peak_dist_; }
    int GetRefineHalfWin()  const { return refine_half_win_; }

    // -------- template / reference --------
    int GetTemplateHalfWin() const { return template_half_win_; }
    int GetReferHalfWin()    const { return refer_half_win_; }

    // -------- candidate pruning --------
    static constexpr int    GetMaxRefsPerSrc()      { return kMaxRefsPerSrc; }
    static constexpr int    GetMaxRefsGlobal()      { return kMaxRefsGlobal; }
    static constexpr double GetRrCvMax()            { return kRrCvMax; }
    int    GetMaternalOverlapTol() const { return maternal_overlap_tol_; }
    static constexpr double GetMaternalOverlapMax() { return kMaternalOverlapMax; }
    int    GetDuplicatePeakTol()   const { return duplicate_peak_tol_; }

    // -------- RR tracking / gap filling --------
    static constexpr bool   GetRrTrackEnable()      { return kRrTrackEnable; }
    static constexpr int    GetRrRefHistBeats()     { return kRrRefHistBeats; }
    static constexpr double GetRrFillGapFactor()    { return kRrFillGapFactor; }
    static constexpr double GetRrFillSearchRatio()  { return kRrFillSearchRatio; }
    static constexpr double GetRrFillAmpRel()       { return kRrFillAmpRel; }
    static constexpr int    GetRrMaxInsertPerGap()  { return kRrMaxInsertPerGap; }

    // -------- final QRS cleaning --------
    int  GetCleanMinRr()  const { return clean_min_rr_; }
    static constexpr bool GetCleanUse() { return kCleanUse; }

private:
    OfflineSlidingConfig();

    // ==================== fs-independent constants ====================

    // Physiological range (bpm)
    static constexpr int kHrMin    = 100;    // fetal HR lower bound (bpm)
    static constexpr int kHrMax    = 180;    // fetal HR upper bound (bpm)
    static constexpr int kHrCenter = 140;    // scoring center (bpm)

    // dis_spike
    static constexpr double kDisSpikeCorrTh = 0.60;  // source dedup threshold

    // Low-fs QRS enhancement
    static constexpr int kQrsBandLow = 8;    // QRS bandpass lower bound (Hz)

    // Candidate pruning
    static constexpr int    kMaxRefsPerSrc      = 1;     // conservative for low fs
    static constexpr int    kMaxRefsGlobal      = 3;
    static constexpr double kRrCvMax            = 0.35;
    static constexpr double kMaternalOverlapMax = 0.40;

    // RR tracking / gap filling
    static constexpr bool   kRrTrackEnable     = true;
    static constexpr int    kRrRefHistBeats    = 6;
    static constexpr double kRrFillGapFactor   = 1.55;
    static constexpr double kRrFillSearchRatio = 0.20;
    static constexpr double kRrFillAmpRel      = 0.35;
    static constexpr int    kRrMaxInsertPerGap = 2;

    // Final QRS cleaning
    static constexpr bool kCleanUse = true;

    // ==================== fs-dependent members ====================

    int fs_{0};                        // sampling rate (Hz)

    // dis_spike
    int dis_spike_trim_win_{0};        // max(round(fs/80), 3)

    // Low-fs QRS enhancement
    int qrs_band_high_{0};            // min(35, floor(0.45*fs)), with guard
    int mwi_win_{0};                  // MWI window width, ~40ms

    // Peak detection
    int min_peak_dist_{0};            // min RR interval, ~280ms
    int max_peak_dist_{0};            // max RR interval, ~650ms
    int refine_half_win_{0};          // peak re-mapping window, ~30ms

    // Template / reference
    int template_half_win_{0};        // ~30ms
    int refer_half_win_{0};           // ~12ms

    // Candidate pruning
    int maternal_overlap_tol_{0};     // ~50ms
    int duplicate_peak_tol_{0};       // ~30ms

    // Final QRS cleaning
    int clean_min_rr_{0};             // <250ms considered duplicate peak

    bool is_init_{false};
};

} // namespace OfflineSliding
DEFAULT_NAMESPACE_END

#endif // OFFLINESLIDINGCONFIG_H_

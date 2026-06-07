#include "OfflineSlidingConfig.h"

#include <stdexcept>
#include <algorithm>
#include <cmath>

DEFAULT_NAMESPACE_BEGIN
namespace OfflineSliding {

OfflineSlidingConfig::OfflineSlidingConfig()
{
    // Default values will be set by Init()
}

OfflineSlidingConfig& OfflineSlidingConfig::GetInstance()
{
    static OfflineSlidingConfig instance;
    return instance;
}

void OfflineSlidingConfig::Init(int fs)
{
    fs_ = fs;

    // -------- dis_spike --------
    // max(round(fs / 80), 3)
    dis_spike_trim_win_ = std::max(static_cast<int>(std::round(static_cast<double>(fs) / 80.0)), 3);

    // -------- low-fs QRS enhancement --------
    // qrs_band_high = min(35, floor(0.45 * fs))
    qrs_band_high_ = std::min(35, static_cast<int>(std::floor(0.45 * fs)));
    if (qrs_band_high_ <= kQrsBandLow) {
        // guard: ensure band_high > band_low
        qrs_band_high_ = std::min(std::max(20, kQrsBandLow + 4),
                                  static_cast<int>(std::floor(0.45 * fs)));
    }
    // mwi_win = max(round(0.04 * fs), 5)   ~40ms
    mwi_win_ = std::max(static_cast<int>(std::round(0.04 * fs)), 5);

    // -------- peak detection --------
    // min_peak_dist = max(round(0.28 * fs), 3)   shortest RR ~280ms
    min_peak_dist_ = std::max(static_cast<int>(std::round(0.28 * fs)), 3);
    // max_peak_dist = max(round(0.65 * fs), 5)   longest RR ~650ms
    max_peak_dist_ = std::max(static_cast<int>(std::round(0.65 * fs)), 5);
    // refine_half_win = max(round(0.03 * fs), 3)  peak re-mapping window
    refine_half_win_ = std::max(static_cast<int>(std::round(0.03 * fs)), 3);

    // -------- template / reference --------
    // template_half_win = max(round(0.03 * fs), 5)
    template_half_win_ = std::max(static_cast<int>(std::round(0.03 * fs)), 5);
    // refer_half_win = max(round(0.012 * fs), 3)
    refer_half_win_ = std::max(static_cast<int>(std::round(0.012 * fs)), 3);

    // -------- candidate pruning --------
    // maternal_overlap_tol = max(round(0.05 * fs), 3)
    maternal_overlap_tol_ = std::max(static_cast<int>(std::round(0.05 * fs)), 3);
    // duplicate_peak_tol = max(round(0.03 * fs), 2)
    duplicate_peak_tol_ = std::max(static_cast<int>(std::round(0.03 * fs)), 2);

    // -------- final QRS cleaning --------
    // clean_min_rr = max(round(0.25 * fs), 3)   <250ms considered duplicate
    clean_min_rr_ = std::max(static_cast<int>(std::round(0.25 * fs)), 3);

    is_init_ = true;
}

void OfflineSlidingConfig::CheckIsInit()
{
    if (!is_init_) {
        throw std::runtime_error(
            "OfflineSlidingConfig is not initialized. "
            "Please call Init() before using it.");
    }
}

} // namespace OfflineSliding
DEFAULT_NAMESPACE_END

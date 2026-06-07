/**
 * @file SpikeDetector.cpp
 * @brief QRS候选峰检测器实现 (对应 MATLAB getspike_desample.m)
 */

#include "core/hr/offline_sliding/qrs/SpikeDetector.h"
#include "core/hr/offline_sliding/qrs/FetalQrsEnhancer.h"
#include "utils/CustomMath.h"
#include "core/common/logger.h"

#include <Eigen/Dense>

#include <vector>
#include <cmath>
#include <algorithm>
#include <numeric>
#include <limits>
#include <set>
#include <string>

DEFAULT_NAMESPACE_BEGIN
namespace OfflineSliding {

namespace {

double SafeMedian(std::vector<double> v)
{
    if (v.empty()) {
        return 0.0;
    }

    const size_t mid = v.size() / 2;
    std::nth_element(v.begin(), v.begin() + mid, v.end());
    return v[mid];
}

double SafeMean(const std::vector<double>& v)
{
    if (v.empty()) {
        return 0.0;
    }

    double s = std::accumulate(v.begin(), v.end(), 0.0);
    return s / static_cast<double>(v.size());
}

double SafeStd(const std::vector<double>& v)
{
    if (v.size() < 2) {
        return 0.0;
    }

    double m = SafeMean(v);
    double acc = 0.0;

    for (double x : v) {
        double d = x - m;
        acc += d * d;
    }

    return std::sqrt(acc / static_cast<double>(v.size() - 1));
}

void ReplaceNonFinite(Eigen::VectorXd& x)
{
    for (int i = 0; i < x.size(); ++i) {
        if (!std::isfinite(x(i))) {
            x(i) = 0.0;
        }
    }
}

Eigen::VectorXd AbsVector(const Eigen::VectorXd& x)
{
    Eigen::VectorXd y(x.size());

    for (int i = 0; i < x.size(); ++i) {
        double v = x(i);
        y(i) = std::isfinite(v) ? std::abs(v) : 0.0;
    }

    return y;
}

struct DetectorTryResult {
    std::vector<int> locs;
    double score = -std::numeric_limits<double>::infinity();
    double threshold = 0.0;
    double hr = 0.0;
    double rr_cv = std::numeric_limits<double>::infinity();
    std::string mode;
};

} // anonymous namespace

// ============================================================
// Public: Detect
// ============================================================

SpikeResult SpikeDetector::Detect(const Eigen::VectorXd& signal, int fs)
{
    SpikeResult result;
    result.score     = -std::numeric_limits<double>::infinity();
    result.threshold = 0.0;
    result.enhanced  = Eigen::VectorXd();

    const int N = static_cast<int>(signal.size());

    if (N < 3 || fs <= 0) {
        return result;
    }

    // -------- 基础参数：全部按 fs 缩放 --------
    const int min_peak_dist = std::max(static_cast<int>(std::round(0.28 * fs)), 3);
    const int refine_half   = std::max(static_cast<int>(std::round(0.03 * fs)), 3);

    // -------- 增强路径 --------
    Eigen::VectorXd env = FetalQrsEnhancer::Enhance(signal, fs);
    ReplaceNonFinite(env);
    result.enhanced = env;

    // -------- 兜底路径：abs(signal) --------
    // ICA 源极性不确定，胎心峰可能为正也可能为负。
    Eigen::VectorXd abs_signal = AbsVector(signal);

    auto calc_thresholds = [](const Eigen::VectorXd& x) {
        std::vector<double> x_vec;
        x_vec.reserve(x.size());

        for (int i = 0; i < x.size(); ++i) {
            if (std::isfinite(x(i))) {
                x_vec.push_back(x(i));
            }
        }

        double medv = SafeMedian(x_vec);

        std::vector<double> abs_dev;
        abs_dev.reserve(x_vec.size());

        for (double v : x_vec) {
            abs_dev.push_back(std::abs(v - medv));
        }

        double madv = SafeMedian(abs_dev) / 0.6745;

        if (!std::isfinite(madv) || madv < std::numeric_limits<double>::epsilon()) {
            madv = SafeStd(x_vec);
        }

        if (!std::isfinite(madv) || madv < std::numeric_limits<double>::epsilon()) {
            madv = 0.01;
        }

        /*
         * 不再用固定 kMinThreshold 做绝对下限。
         * 原因：不同增强器/不同采样率下 envelope 尺度可能不同。
         * 这里使用从严到松的 MAD 阈值。
         */
        std::vector<double> factors = {
            8.0, 6.0, 4.5, 3.5, 2.8, 2.2, 1.8, 1.4, 1.0, 0.7, 0.5
        };

        std::vector<double> thresholds;
        thresholds.reserve(factors.size());

        for (double f : factors) {
            thresholds.push_back(medv + f * madv);
        }

        return std::make_tuple(thresholds, medv, madv);
    };

    auto score_locs = [fs](const std::vector<int>& locs) {
        if (locs.empty()) {
            return DetectorTryResult{};
        }

        DetectorTryResult r;
        r.locs = locs;

        if (locs.size() >= 2) {
            std::vector<double> rr;
            rr.reserve(locs.size() - 1);

            for (size_t i = 1; i < locs.size(); ++i) {
                rr.push_back(static_cast<double>(locs[i] - locs[i - 1]));
            }

            double rr_median = SafeMedian(rr);
            double rr_mean   = SafeMean(rr);
            double rr_std    = SafeStd(rr);

            double rr_cv = rr_std / std::max(rr_mean, std::numeric_limits<double>::epsilon());
            double hr    = (rr_median > 0.0) ? 60.0 * static_cast<double>(fs) / rr_median : 0.0;

            r.hr = hr;
            r.rr_cv = rr_cv;

            /*
             * 这里不做硬过滤，只做软评分。
             * 外层 BuildReferenceCandidates 会继续做：
             * 1. peak_count 范围过滤
             * 2. HR 范围过滤
             * 3. RR-CV 过滤
             * 4. maternal overlap 过滤
             */
            r.score =
                kScoreRrCvWeight / (rr_cv + kScoreRrCvBias)
                - kScoreHrWeight * std::abs(hr - kScoreHrCenter)
                + kScorePeakWeight * static_cast<double>(locs.size());
        } else {
            /*
             * 单个峰也返回弱评分，不在 Detect 内部清空。
             */
            r.hr = 0.0;
            r.rr_cv = std::numeric_limits<double>::infinity();
            r.score = -1000.0 + kScorePeakWeight * static_cast<double>(locs.size());
        }

        return r;
    };

    auto try_detect = [&](const Eigen::VectorXd& peak_signal,
                          const Eigen::VectorXd& refine_signal,
                          const std::string& mode) {
        DetectorTryResult best;
        best.mode = mode;

        if (peak_signal.size() < 3) {
            return best;
        }

        auto [thresholds, medv, madv] = calc_thresholds(peak_signal);

        double sig_min = peak_signal.minCoeff();
        double sig_max = peak_signal.maxCoeff();
        double sig_mean = peak_signal.mean();

        // LOGGER_DEBUG("[SpikeDetector] mode={}, N={}, fs={}, min_peak_dist={}, refine_half={}, min={}, max={}, mean={}, med={}, mad={}",
        //              mode, peak_signal.size(), fs, min_peak_dist, refine_half,
        //              sig_min, sig_max, sig_mean, medv, madv);

        for (size_t i = 0; i < thresholds.size(); ++i) {
            double th_try = thresholds[i];

            std::vector<int> locs = FindPeaks(peak_signal, th_try, min_peak_dist);

            if (i < 4 || !locs.empty()) {
                // LOGGER_DEBUG("[SpikeDetector] mode={}, th_idx={}, th={}, raw_locs={}",
                            //  mode, i, th_try, locs.size());
            }

            if (locs.empty()) {
                continue;
            }

            std::vector<int> locs_refined =
                RefinePeakLocations(refine_signal, locs, refine_half);

            std::set<int> unique_set(locs_refined.begin(), locs_refined.end());
            locs_refined.clear();

            for (int loc : unique_set) {
                if (loc >= 0 && loc < N) {
                    locs_refined.push_back(loc);
                }
            }

            // LOGGER_DEBUG("[SpikeDetector] mode={}, th_idx={}, refined_locs={}",
            //              mode, i, locs_refined.size());

            if (locs_refined.empty()) {
                continue;
            }

            DetectorTryResult cur = score_locs(locs_refined);
            cur.threshold = th_try;
            cur.mode = mode;

            // LOGGER_DEBUG("[SpikeDetector] mode={}, th_idx={}, score={}, hr={}, rr_cv={}, locs={}",
            //              mode, i, cur.score, cur.hr, cur.rr_cv, cur.locs.size());

            if (cur.score > best.score) {
                best = std::move(cur);
            }
        }

        return best;
    };

    // -------- 路径 1：增强包络检测 --------
    DetectorTryResult best_env = try_detect(env, signal, "enhanced_env");

    // -------- 路径 2：abs(signal) 检测 --------
    DetectorTryResult best_abs = try_detect(abs_signal, signal, "abs_signal");

    DetectorTryResult best = best_env;

    if (best_abs.score > best.score) {
        best = std::move(best_abs);
    }

    if (!best.locs.empty()) {
        result.peak_locs = best.locs;
        result.score     = best.score;
        result.threshold = best.threshold;

        LOGGER_DEBUG("[SpikeDetector] final mode={}, peaks={}, score={}, threshold={}, hr={}, rr_cv={}",
                     best.mode,
                     result.peak_locs.size(),
                     result.score,
                     result.threshold,
                     best.hr,
                     best.rr_cv);
    } else {
        // LOGGER_DEBUG("[SpikeDetector] final empty. env_max={}, abs_signal_max={}",
                    //  env.maxCoeff(), abs_signal.maxCoeff());
    }

    return result;
}

// ============================================================
// Private: FindPeaks
// 简易 findpeaks 实现，带 MinPeakHeight + MinPeakDistance
// ============================================================

std::vector<int> SpikeDetector::FindPeaks(const Eigen::VectorXd& signal,
                                          double min_peak_height,
                                          int min_peak_dist)
{
    const int N = static_cast<int>(signal.size());

    if (N < 3) {
        return {};
    }

    std::vector<std::pair<int, double>> candidates;
    candidates.reserve(N / std::max(min_peak_dist, 1));

    // Step 1: 找所有局部极大值且满足高度阈值
    for (int i = 1; i < N - 1; ++i) {
        double prev = signal(i - 1);
        double curr = signal(i);
        double next = signal(i + 1);

        if (!std::isfinite(curr)) {
            continue;
        }

        if (curr > prev && curr >= next && curr >= min_peak_height) {
            candidates.emplace_back(i, curr);
        }
    }

    if (candidates.empty()) {
        return {};
    }

    // Step 2: 按峰值降序排列，贪心选取满足 MinPeakDistance 的峰
    std::sort(candidates.begin(), candidates.end(),
              [](const std::pair<int, double>& a,
                 const std::pair<int, double>& b) {
                  return a.second > b.second;
              });

    std::vector<int> selected;
    std::vector<bool> occupied(N, false);

    for (const auto& item : candidates) {
        int idx = item.first;

        if (idx < 0 || idx >= N) {
            continue;
        }

        if (occupied[idx]) {
            continue;
        }

        selected.push_back(idx);

        int left  = std::max(0, idx - min_peak_dist + 1);
        int right = std::min(N - 1, idx + min_peak_dist - 1);

        for (int k = left; k <= right; ++k) {
            occupied[k] = true;
        }
    }

    std::sort(selected.begin(), selected.end());
    return selected;
}

// ============================================================
// Private: RefinePeakLocations
// 在原始信号上寻找候选峰附近的局部绝对极值
// ============================================================

std::vector<int> SpikeDetector::RefinePeakLocations(const Eigen::VectorXd& signal,
                                                    const std::vector<int>& locs,
                                                    int refine_half)
{
    const int N = static_cast<int>(signal.size());

    std::vector<int> refined;
    refined.reserve(locs.size());

    if (N <= 0) {
        return refined;
    }

    for (int center : locs) {
        if (center < 0 || center >= N) {
            continue;
        }

        int s = std::max(0, center - refine_half);
        int e = std::min(N - 1, center + refine_half);

        int best_idx = s;
        double best_val = std::abs(signal(s));

        for (int i = s + 1; i <= e; ++i) {
            double v = std::abs(signal(i));

            if (v > best_val) {
                best_val = v;
                best_idx = i;
            }
        }

        refined.push_back(best_idx);
    }

    return refined;
}

} // namespace OfflineSliding
DEFAULT_NAMESPACE_END
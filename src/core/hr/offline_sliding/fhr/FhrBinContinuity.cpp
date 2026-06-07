/**
 * @file FhrBinContinuity.cpp
 * @brief FHR bin 级连续性控制实现
 *        (ported from apply_fhr_bin_continuity.m)
 */

#include "core/hr/offline_sliding/fhr/FhrBinContinuity.h"

#include <numeric>

DEFAULT_NAMESPACE_BEGIN
namespace OfflineSliding {

// ======================================================================
// Apply — 主方法
// ======================================================================
FhrBinResult FhrBinContinuity::Apply(const Eigen::VectorXd& t_grid,
                                     const Eigen::VectorXd& fhr_grid,
                                     const FhrGridDebug& dbg,
                                     double total_sec,
                                     const FhrBinConfig& cfg)
{
    const double NaN = std::numeric_limits<double>::quiet_NaN();
    FhrBinResult result;
    result.fhr_out = fhr_grid; // 工作副本

    int grid_len = static_cast<int>(t_grid.size());

    // 计算栅格步长 dt
    double dt = 0.25; // 默认 4Hz
    if (grid_len >= 2) {
        // 取中值 dt
        std::vector<double> diffs(grid_len - 1);
        for (int i = 0; i < grid_len - 1; ++i) {
            diffs[i] = t_grid(i + 1) - t_grid(i);
        }
        dt = CalcMedian(diffs);
        if (!std::isfinite(dt) || dt <= 0.0) {
            dt = 0.25;
        }
    }
    int max_gap_pts = std::max(static_cast<int>(std::round(cfg.fill_short_hole_sec / dt)), 1);

    // -------- 原始 beat 点信息 --------
    const Eigen::VectorXd& t_raw = dbg.t_bpm_raw;
    const Eigen::VectorXd& bpm_raw = dbg.bpm_raw;
    const std::vector<bool>& valid_mask = dbg.valid_mask;

    int n_beats = static_cast<int>(t_raw.size());

    // 收集有效 beat
    std::vector<double> t_valid_vec, bpm_valid_vec;
    for (int i = 0; i < n_beats; ++i) {
        if (i < static_cast<int>(valid_mask.size()) && valid_mask[i]) {
            t_valid_vec.push_back(t_raw(i));
            bpm_valid_vec.push_back(bpm_raw(i));
        }
    }

    // -------- bin 边界 --------
    double bin_end_time = std::ceil(total_sec / cfg.bin_sec) * cfg.bin_sec;
    int n_bin = static_cast<int>(std::round(bin_end_time / cfg.bin_sec));
    if (n_bin <= 0) {
        return result;
    }

    result.bin_info.resize(n_bin);
    double prev_good_hr = NaN;
    int bad_run = 0;

    // -------- 逐 bin 处理 --------
    for (int k = 0; k < n_bin; ++k) {
        double t0 = k * cfg.bin_sec;
        double t1 = (k + 1) * cfg.bin_sec;

        // 当前 bin 范围内的原始 beat
        std::vector<double> bpm_raw_bin;
        for (int i = 0; i < n_beats; ++i) {
            if (t_raw(i) >= t0 && t_raw(i) < t1) {
                bpm_raw_bin.push_back(bpm_raw(i));
            }
        }

        // 当前 bin 范围内的有效 beat
        std::vector<double> bpm_val_bin;
        for (size_t i = 0; i < t_valid_vec.size(); ++i) {
            if (t_valid_vec[i] >= t0 && t_valid_vec[i] < t1) {
                bpm_val_bin.push_back(bpm_valid_vec[i]);
            }
        }

        // 当前 bin 在 grid 上的索引范围
        int grid_start = -1, grid_end = -1;
        for (int j = 0; j < grid_len; ++j) {
            if (t_grid(j) >= t0 && t_grid(j) < t1) {
                if (grid_start < 0) grid_start = j;
                grid_end = j;
            }
        }

        int n_raw_bin = static_cast<int>(bpm_raw_bin.size());
        int n_valid_bin = static_cast<int>(bpm_val_bin.size());

        double valid_ratio = (n_raw_bin > 0) ?
            static_cast<double>(n_valid_bin) / n_raw_bin : 0.0;

        // -------- bin 统计 --------
        double hr_med = NaN;
        double hr_iqr = std::numeric_limits<double>::infinity();

        if (!bpm_val_bin.empty()) {
            hr_med = CalcMedian(bpm_val_bin);
            if (bpm_val_bin.size() >= 4) {
                hr_iqr = CalcIqr(bpm_val_bin);
            } else if (bpm_val_bin.size() >= 2) {
                hr_iqr = *std::max_element(bpm_val_bin.begin(), bpm_val_bin.end()) -
                         *std::min_element(bpm_val_bin.begin(), bpm_val_bin.end());
            } else {
                hr_iqr = 0.0;
            }
        }

        double dev_prev = 0.0;
        if (std::isfinite(prev_good_hr) && std::isfinite(hr_med)) {
            dev_prev = std::abs(hr_med - prev_good_hr);
        }

        // ==============================
        // 质量状态判定
        // ==============================
        BinState state = BinState::Bad;

        if (n_valid_bin >= cfg.min_valid_count_good &&
            valid_ratio >= cfg.min_valid_ratio_good &&
            hr_iqr <= cfg.iqr_good_bpm &&
            dev_prev <= cfg.good_dev_bpm) {

            state = BinState::Good;

        } else if (n_valid_bin >= cfg.min_valid_count_suspect &&
                   valid_ratio >= cfg.min_valid_ratio_suspect &&
                   hr_iqr <= cfg.iqr_suspect_bpm &&
                   dev_prev <= cfg.suspect_dev_bpm) {

            state = BinState::Suspect;
        }

        // ==============================
        // 连续性动作
        // ==============================
        BinAction action = BinAction::Keep;

        if (grid_start >= 0 && grid_end >= grid_start) {
            int seg_len = grid_end - grid_start + 1;
            Eigen::VectorXd seg = result.fhr_out.segment(grid_start, seg_len);

            switch (state) {
            case BinState::Good: {
                seg = FillShortNanGaps(seg, max_gap_pts);

                // 更新 prev_good_hr
                std::vector<double> finite_vals;
                for (int i = 0; i < seg_len; ++i) {
                    if (std::isfinite(seg(i))) {
                        finite_vals.push_back(seg(i));
                    }
                }
                if (!finite_vals.empty()) {
                    prev_good_hr = CalcMedian(finite_vals);
                    bad_run = 0;
                }
                break;
            }

            case BinState::Suspect: {
                seg = FillShortNanGaps(seg, max_gap_pts);

                if (std::isfinite(prev_good_hr)) {
                    for (int i = 0; i < seg_len; ++i) {
                        if (std::isfinite(seg(i))) {
                            seg(i) = cfg.suspect_blend_alpha * seg(i) +
                                     (1.0 - cfg.suspect_blend_alpha) * prev_good_hr;
                        }
                    }
                    action = BinAction::Blend;
                }

                // 更新 prev_good_hr (滑动融合)
                std::vector<double> finite_vals;
                for (int i = 0; i < seg_len; ++i) {
                    if (std::isfinite(seg(i))) {
                        finite_vals.push_back(seg(i));
                    }
                }
                if (!finite_vals.empty()) {
                    double cur_med = CalcMedian(finite_vals);
                    if (std::isfinite(prev_good_hr)) {
                        prev_good_hr = 0.5 * prev_good_hr + 0.5 * cur_med;
                    } else {
                        prev_good_hr = cur_med;
                    }
                    bad_run = 0;
                }
                break;
            }

            case BinState::Bad: {
                if (std::isfinite(prev_good_hr) && bad_run < cfg.max_hold_bad_bins) {
                    seg.setConstant(prev_good_hr);
                    action = BinAction::HoldPrev;
                    bad_run += 1;
                } else {
                    seg.setConstant(NaN);
                    action = BinAction::Mute;
                    bad_run += 1;
                }
                break;
            }
            } // switch

            result.fhr_out.segment(grid_start, seg_len) = seg;
        }

        // -------- 填充 bin_info --------
        BinInfo& bi = result.bin_info[k];
        bi.t0 = t0;
        bi.t1 = t1;
        bi.n_raw = n_raw_bin;
        bi.n_valid = n_valid_bin;
        bi.valid_ratio = valid_ratio;
        bi.hr_med = hr_med;
        bi.hr_iqr = hr_iqr;
        bi.dev_prev = dev_prev;
        bi.state = state;
        bi.action = action;
    }

    return result;
}

// ======================================================================
// FillShortNanGaps — 短 NaN 间隙线性插值填补
// ======================================================================
Eigen::VectorXd FhrBinContinuity::FillShortNanGaps(const Eigen::VectorXd& x, int max_gap_pts)
{
    Eigen::VectorXd y = x;
    int n = static_cast<int>(y.size());
    if (n == 0) return y;

    // 标记 NaN 位置
    std::vector<bool> nan_mask(n, false);
    bool has_nan = false;
    for (int i = 0; i < n; ++i) {
        nan_mask[i] = std::isnan(y(i));
        if (nan_mask[i]) has_nan = true;
    }
    if (!has_nan) return y;

    // 查找 NaN 段
    std::vector<int> gap_start, gap_end;
    bool in_gap = false;
    for (int i = 0; i < n; ++i) {
        if (nan_mask[i] && !in_gap) {
            gap_start.push_back(i);
            in_gap = true;
        } else if (!nan_mask[i] && in_gap) {
            gap_end.push_back(i - 1);
            in_gap = false;
        }
    }
    if (in_gap) {
        gap_end.push_back(n - 1);
    }

    // 填补短间隙
    for (size_t i = 0; i < gap_start.size(); ++i) {
        int s = gap_start[i];
        int e = gap_end[i];
        int gap_len = e - s + 1;

        if (gap_len > max_gap_pts) continue;

        int left = s - 1;
        int right = e + 1;

        if (left < 0 || right >= n) continue;
        if (!std::isfinite(y(left)) || !std::isfinite(y(right))) continue;

        // 线性插值
        for (int j = s; j <= e; ++j) {
            double alpha = static_cast<double>(j - left) / static_cast<double>(right - left);
            y(j) = y(left) + alpha * (y(right) - y(left));
        }
    }

    return y;
}

// ======================================================================
// CalcIqr — 四分位距 (Q3 - Q1)
// ======================================================================
double FhrBinContinuity::CalcIqr(const std::vector<double>& data)
{
    if (data.size() < 2) return 0.0;

    std::vector<double> sorted = data;
    std::sort(sorted.begin(), sorted.end());

    int n = static_cast<int>(sorted.size());

    // Q1: 25th percentile (linear interpolation)
    double q1_idx = 0.25 * (n - 1);
    int q1_lo = static_cast<int>(std::floor(q1_idx));
    int q1_hi = static_cast<int>(std::ceil(q1_idx));
    double q1_frac = q1_idx - q1_lo;
    double q1 = sorted[q1_lo] + q1_frac * (sorted[q1_hi] - sorted[q1_lo]);

    // Q3: 75th percentile
    double q3_idx = 0.75 * (n - 1);
    int q3_lo = static_cast<int>(std::floor(q3_idx));
    int q3_hi = static_cast<int>(std::ceil(q3_idx));
    double q3_frac = q3_idx - q3_lo;
    double q3 = sorted[q3_lo] + q3_frac * (sorted[q3_hi] - sorted[q3_lo]);

    return q3 - q1;
}

// ======================================================================
// CalcMedian — 中值计算
// ======================================================================
double FhrBinContinuity::CalcMedian(const std::vector<double>& data)
{
    if (data.empty()) return std::numeric_limits<double>::quiet_NaN();

    std::vector<double> sorted = data;
    std::sort(sorted.begin(), sorted.end());

    int n = static_cast<int>(sorted.size());
    if (n % 2 == 1) {
        return sorted[n / 2];
    } else {
        return (sorted[n / 2 - 1] + sorted[n / 2]) / 2.0;
    }
}

} // namespace OfflineSliding
DEFAULT_NAMESPACE_END

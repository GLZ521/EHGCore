/**
 * @file FhrBadBinRepairer.cpp
 * @brief FHR 坏 bin 桥接修复实现
 *        (ported from repair_fhr_bad_bins.m)
 */

#include "core/hr/offline_sliding/fhr/FhrBadBinRepairer.h"

DEFAULT_NAMESPACE_BEGIN
namespace OfflineSliding {

// ======================================================================
// Repair — 主方法
// ======================================================================
FhrRepairResult FhrBadBinRepairer::Repair(
    const Eigen::VectorXd& t_grid,
    const Eigen::VectorXd& fhr_in,
    const std::vector<BinInfo>& bin_info,
    const FhrBridgeConfig& cfg)
{
    int grid_len = static_cast<int>(t_grid.size());

    FhrRepairResult result;
    result.fhr_grid = fhr_in;
    result.bridge_mask.assign(grid_len, false);

    if (!cfg.enable_bridge) {
        return result;
    }

    int n_bin = static_cast<int>(bin_info.size());
    if (n_bin == 0) return result;

    // -------- 标记 bad bin --------
    std::vector<bool> is_bad(n_bin, false);
    bool any_bad = false;
    for (int i = 0; i < n_bin; ++i) {
        is_bad[i] = (bin_info[i].state == BinState::Bad);
        if (is_bad[i]) any_bad = true;
    }
    if (!any_bad) return result;

    // -------- 找连续 bad run (0-based) --------
    std::vector<int> run_start, run_end;
    {
        bool in_run = false;
        for (int i = 0; i < n_bin; ++i) {
            if (is_bad[i] && !in_run) {
                run_start.push_back(i);
                in_run = true;
            } else if (!is_bad[i] && in_run) {
                run_end.push_back(i - 1);
                in_run = false;
            }
        }
        if (in_run) run_end.push_back(n_bin - 1);
    }

    // -------- 逐 run 检查桥接条件 --------
    for (int r = 0; r < static_cast<int>(run_start.size()); ++r) {
        int s_bin = run_start[r];
        int e_bin = run_end[r];
        int run_len = e_bin - s_bin + 1;

        // 条件1: run_len <= max_bridge_bins
        if (run_len > cfg.max_bridge_bins) continue;

        // 条件2: 左右邻接 bin 存在且不是 bad
        int left_bin = s_bin - 1;
        int right_bin = e_bin + 1;
        if (left_bin < 0 || right_bin >= n_bin) continue;
        if (bin_info[left_bin].state == BinState::Bad ||
            bin_info[right_bin].state == BinState::Bad) continue;

        // 条件3: 前后 hr_med 有限且偏差不超过阈值
        double hr_left = bin_info[left_bin].hr_med;
        double hr_right = bin_info[right_bin].hr_med;
        if (!std::isfinite(hr_left) || !std::isfinite(hr_right)) continue;
        if (std::abs(hr_left - hr_right) > cfg.max_bridge_dev_bpm) continue;

        // -------- 确定 grid 范围 --------
        double t0 = bin_info[s_bin].t0;
        double t1 = bin_info[e_bin].t1;

        std::vector<int> grid_idx;
        for (int j = 0; j < grid_len; ++j) {
            if (t_grid(j) >= t0 && t_grid(j) < t1) {
                grid_idx.push_back(j);
            }
        }
        if (grid_idx.empty()) continue;

        // -------- 查找左右端点 --------
        int left_idx = -1;
        for (int j = grid_idx.front() - 1; j >= 0; --j) {
            if (std::isfinite(result.fhr_grid(j))) {
                left_idx = j;
                break;
            }
        }

        int right_idx = -1;
        for (int j = grid_idx.back() + 1; j < grid_len; ++j) {
            if (std::isfinite(result.fhr_grid(j))) {
                right_idx = j;
                break;
            }
        }

        if (left_idx < 0 || right_idx < 0) continue;

        double y0 = result.fhr_grid(left_idx);
        double y1 = result.fhr_grid(right_idx);
        if (!std::isfinite(y0) || !std::isfinite(y1)) continue;

        // -------- 线性插值填充 --------
        int n_fill = static_cast<int>(grid_idx.size());
        for (int i = 0; i < n_fill; ++i) {
            // linspace(y0, y1, n_fill + 2) 去头尾
            double alpha = static_cast<double>(i + 1) / static_cast<double>(n_fill + 1);
            result.fhr_grid(grid_idx[i]) = y0 + alpha * (y1 - y0);
            result.bridge_mask[grid_idx[i]] = true;
        }
    }

    // -------- 可选: 平滑非桥接段 --------
    if (cfg.smooth_after_bridge) {
        result.fhr_grid = SmoothNonbridgeSegments(result.fhr_grid, result.bridge_mask);
    }

    return result;
}

// ======================================================================
// SmoothNonbridgeSegments — 只平滑非桥接段
// ======================================================================
Eigen::VectorXd FhrBadBinRepairer::SmoothNonbridgeSegments(
    const Eigen::VectorXd& x,
    const std::vector<bool>& bridge_mask)
{
    Eigen::VectorXd y = x;
    int n = static_cast<int>(y.size());
    if (n == 0) return y;

    // 找出有限且非桥接的段
    std::vector<bool> finite_mask(n, false);
    for (int i = 0; i < n; ++i) {
        finite_mask[i] = std::isfinite(x(i)) && !bridge_mask[i];
    }

    // 查找连续段
    std::vector<int> seg_start, seg_end;
    {
        bool in_seg = false;
        for (int i = 0; i < n; ++i) {
            if (finite_mask[i] && !in_seg) {
                seg_start.push_back(i);
                in_seg = true;
            } else if (!finite_mask[i] && in_seg) {
                seg_end.push_back(i - 1);
                in_seg = false;
            }
        }
        if (in_seg) seg_end.push_back(n - 1);
    }

    // 对每段做 movmedian(3)
    for (size_t k = 0; k < seg_start.size(); ++k) {
        int s = seg_start[k];
        int e = seg_end[k];
        int seg_len = e - s + 1;

        if (seg_len >= 3) {
            Eigen::VectorXd seg = y.segment(s, seg_len);
            seg = CalcMovMedian(seg, 3);
            y.segment(s, seg_len) = seg;
        }
    }

    return y;
}

// ======================================================================
// CalcMovMedian — 滑动中值
// ======================================================================
Eigen::VectorXd FhrBadBinRepairer::CalcMovMedian(const Eigen::VectorXd& x, int win)
{
    int n = static_cast<int>(x.size());
    Eigen::VectorXd result(n);
    int half = win / 2;

    for (int i = 0; i < n; ++i) {
        int lo = std::max(0, i - half);
        int hi = std::min(n - 1, i + half);

        std::vector<double> vals;
        for (int j = lo; j <= hi; ++j) {
            if (std::isfinite(x(j))) {
                vals.push_back(x(j));
            }
        }

        if (vals.empty()) {
            result(i) = std::numeric_limits<double>::quiet_NaN();
        } else {
            std::sort(vals.begin(), vals.end());
            int m = static_cast<int>(vals.size());
            if (m % 2 == 1) {
                result(i) = vals[m / 2];
            } else {
                result(i) = (vals[m / 2 - 1] + vals[m / 2]) / 2.0;
            }
        }
    }

    return result;
}

} // namespace OfflineSliding
DEFAULT_NAMESPACE_END

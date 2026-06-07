/**
 * @file FhrScatterRepairer.cpp
 * @brief FHR 散乱段显示层修复实现
 *        (ported from repair_hr_scatter_runs_for_display.m)
 */

#include "core/hr/offline_sliding/fhr/FhrScatterRepairer.h"
#include <set>
#include <numeric>

DEFAULT_NAMESPACE_BEGIN
namespace OfflineSliding {

// ======================================================================
// Repair — 主方法
// ======================================================================
FhrScatterResult FhrScatterRepairer::Repair(
    const Eigen::VectorXd& t_grid,
    const Eigen::VectorXd& fhr_in,
    const FhrGridDebug& dbg,
    const std::vector<BadRunDetail>& run_detail,
    const FhrScatterConfig& cfg)
{
    int grid_len = static_cast<int>(t_grid.size());

    FhrScatterResult result;
    result.fhr_grid = fhr_in;
    result.scatter_mask.assign(grid_len, false);

    if (!cfg.enable_scatter_repair || run_detail.empty()) {
        return result;
    }

    // -------- 原始 beat 信息 --------
    const Eigen::VectorXd& t_raw = dbg.t_bpm_raw;
    const Eigen::VectorXd& bpm_raw = dbg.bpm_raw;
    const std::vector<bool>& valid_mask = dbg.valid_mask;
    int n_beats = static_cast<int>(t_raw.size());

    // -------- 逐 run 处理 --------
    for (const auto& rd : run_detail) {
        // 只处理 hr_scatter_high
        if (rd.cause != "hr_scatter_high") continue;

        // 限制修复长度
        if (rd.len_bins > cfg.max_repair_bins) continue;

        double t0 = rd.t0;
        double t1 = rd.t1;

        // -------- 找到 run 内的原始 beat 点 --------
        std::vector<int> in_run_idx;
        for (int i = 0; i < n_beats; ++i) {
            if (t_raw(i) >= t0 && t_raw(i) < t1) {
                in_run_idx.push_back(i);
            }
        }
        if (static_cast<int>(in_run_idx.size()) < 3) continue;

        // -------- 左右锚点: 已通过有效性筛选的点 --------
        std::vector<int> left_idx_all;
        std::vector<int> right_idx_all;
        for (int i = 0; i < n_beats; ++i) {
            if (i < static_cast<int>(valid_mask.size()) && valid_mask[i]) {
                if (t_raw(i) < t0) {
                    left_idx_all.push_back(i);
                } else if (t_raw(i) >= t1) {
                    right_idx_all.push_back(i);
                }
            }
        }

        if (static_cast<int>(left_idx_all.size()) < cfg.anchor_min_pts ||
            static_cast<int>(right_idx_all.size()) < cfg.anchor_min_pts) {
            continue;
        }

        // 取最近的 anchor_min_pts 个
        int left_start = std::max(0, static_cast<int>(left_idx_all.size()) - cfg.anchor_min_pts);
        std::vector<double> left_bpm;
        for (int i = left_start; i < static_cast<int>(left_idx_all.size()); ++i) {
            left_bpm.push_back(bpm_raw(left_idx_all[i]));
        }

        int right_count = std::min(cfg.anchor_min_pts, static_cast<int>(right_idx_all.size()));
        std::vector<double> right_bpm;
        for (int i = 0; i < right_count; ++i) {
            right_bpm.push_back(bpm_raw(right_idx_all[i]));
        }

        double hr_left = CalcMedian(left_bpm);
        double hr_right = CalcMedian(right_bpm);

        if (!std::isfinite(hr_left) || !std::isfinite(hr_right)) continue;

        // 前后锚点差异过大，不修
        if (std::abs(hr_left - hr_right) > cfg.anchor_dev_bpm) continue;

        // -------- run 内 beat 数据 --------
        std::vector<double> t_run, bpm_run;
        std::vector<bool> valid_run;
        for (int idx : in_run_idx) {
            t_run.push_back(t_raw(idx));
            bpm_run.push_back(bpm_raw(idx));
            valid_run.push_back(
                idx < static_cast<int>(valid_mask.size()) && valid_mask[idx]);
        }

        if (t_run.size() < 2) continue;

        // -------- 构造目标趋势: 前后锚点线性过渡 --------
        std::vector<double> target_run(t_run.size());
        for (size_t i = 0; i < t_run.size(); ++i) {
            double alpha = (t1 > t0) ? (t_run[i] - t0) / (t1 - t0) : 0.0;
            target_run[i] = hr_left + alpha * (hr_right - hr_left);
        }

        // -------- 显示层修复: 无效或偏离过大的 -> target --------
        std::vector<double> bpm_disp = bpm_run;
        for (size_t i = 0; i < bpm_disp.size(); ++i) {
            bool do_replace = !valid_run[i] ||
                              std::abs(bpm_run[i] - target_run[i]) > cfg.replace_dev_bpm;
            if (do_replace) {
                bpm_disp[i] = target_run[i];
            }
        }

        // -------- 找出 grid 内对应索引 --------
        std::vector<int> grid_idx;
        for (int j = 0; j < grid_len; ++j) {
            if (t_grid(j) >= t0 && t_grid(j) < t1) {
                grid_idx.push_back(j);
            }
        }
        if (static_cast<int>(grid_idx.size()) < 2) continue;

        // -------- 去重后插值 --------
        std::vector<double> t_run_u, bpm_disp_u;
        {
            // 收集唯一的 t 值
            std::vector<size_t> order(t_run.size());
            std::iota(order.begin(), order.end(), 0);
            // 去重: 保留首次出现
            std::vector<bool> seen(t_run.size(), false);
            std::set<double> t_set;
            for (size_t i = 0; i < t_run.size(); ++i) {
                if (t_set.find(t_run[i]) == t_set.end()) {
                    t_set.insert(t_run[i]);
                    t_run_u.push_back(t_run[i]);
                    bpm_disp_u.push_back(bpm_disp[i]);
                }
            }
        }

        if (t_run_u.size() < 2) continue;

        // -------- 线性插值到 grid --------
        Eigen::VectorXd t_known(t_run_u.size());
        Eigen::VectorXd v_known(t_run_u.size());
        for (size_t i = 0; i < t_run_u.size(); ++i) {
            t_known(i) = t_run_u[i];
            v_known(i) = bpm_disp_u[i];
        }

        Eigen::VectorXd t_query(grid_idx.size());
        for (size_t i = 0; i < grid_idx.size(); ++i) {
            t_query(i) = t_grid(grid_idx[i]);
        }

        Eigen::VectorXd fhr_seg = LinearInterp(t_known, v_known, t_query);

        for (size_t i = 0; i < grid_idx.size(); ++i) {
            result.fhr_grid(grid_idx[i]) = fhr_seg(i);
            result.scatter_mask[grid_idx[i]] = true;
        }
    }

    return result;
}

// ======================================================================
// LinearInterp — 线性插值 (类似 MATLAB interp1 'linear', extrap=NaN)
// ======================================================================
Eigen::VectorXd FhrScatterRepairer::LinearInterp(
    const Eigen::VectorXd& t_known,
    const Eigen::VectorXd& v_known,
    const Eigen::VectorXd& t_query)
{
    int n_known = static_cast<int>(t_known.size());
    int n_query = static_cast<int>(t_query.size());
    Eigen::VectorXd result(n_query);

    for (int i = 0; i < n_query; ++i) {
        double t = t_query(i);

        // 超出范围 -> NaN
        if (t < t_known(0) || t > t_known(n_known - 1)) {
            result(i) = std::numeric_limits<double>::quiet_NaN();
            continue;
        }

        // 二分查找
        int lo = 0, hi = n_known - 1;
        while (lo < hi - 1) {
            int mid = (lo + hi) / 2;
            if (t_known(mid) <= t) {
                lo = mid;
            } else {
                hi = mid;
            }
        }

        if (std::abs(t_known(hi) - t_known(lo)) < 1e-15) {
            result(i) = v_known(lo);
        } else {
            double alpha = (t - t_known(lo)) / (t_known(hi) - t_known(lo));
            result(i) = v_known(lo) + alpha * (v_known(hi) - v_known(lo));
        }
    }

    return result;
}

// ======================================================================
// CalcMedian — 中值计算 (omit NaN)
// ======================================================================
double FhrScatterRepairer::CalcMedian(const std::vector<double>& data)
{
    std::vector<double> finite_vals;
    finite_vals.reserve(data.size());
    for (double x : data) {
        if (std::isfinite(x)) finite_vals.push_back(x);
    }
    if (finite_vals.empty()) return std::numeric_limits<double>::quiet_NaN();

    std::sort(finite_vals.begin(), finite_vals.end());
    int n = static_cast<int>(finite_vals.size());
    if (n % 2 == 1) {
        return finite_vals[n / 2];
    } else {
        return (finite_vals[n / 2 - 1] + finite_vals[n / 2]) / 2.0;
    }
}

} // namespace OfflineSliding
DEFAULT_NAMESPACE_END

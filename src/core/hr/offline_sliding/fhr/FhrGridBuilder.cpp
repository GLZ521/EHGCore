/**
 * @file FhrGridBuilder.cpp
 * @brief FHR 栅格构建器实现
 *        (ported from build_fhr_grid_robust.m)
 */

#include "core/hr/offline_sliding/fhr/FhrGridBuilder.h"

#include <set>
#include <numeric>

DEFAULT_NAMESPACE_BEGIN
namespace OfflineSliding {

// ======================================================================
// Build — 主方法
// ======================================================================
FhrGridResult FhrGridBuilder::Build(const std::vector<int>& qrs_positions,
                                    int total_samples,
                                    double fs,
                                    const FhrGridConfig& cfg)
{
    const double NaN = std::numeric_limits<double>::quiet_NaN();
    FhrGridResult result;

    // -------- 构建时间栅格 --------
    double total_time = static_cast<double>(total_samples - 1) / fs;
    int grid_len = static_cast<int>(std::floor(total_time * cfg.out_fs)) + 1;
    result.t_grid.resize(grid_len);
    for (int i = 0; i < grid_len; ++i) {
        result.t_grid(i) = static_cast<double>(i) / cfg.out_fs;
    }
    result.fhr_grid = Eigen::VectorXd::Constant(grid_len, NaN);

    if (qrs_positions.empty()) {
        return result;
    }

    // -------- 预清洗 QRS (去重 + 范围限制, 0-based) --------
    std::set<int> qrs_set;
    for (int pos : qrs_positions) {
        if (pos >= 0 && pos < total_samples) {
            qrs_set.insert(pos);
        }
    }

    std::vector<int> qrs(qrs_set.begin(), qrs_set.end());

    if (qrs.size() < 3) {
        return result;
    }

    // -------- QRS 差分 → BPM --------
    int n_rr = static_cast<int>(qrs.size()) - 1;
    Eigen::VectorXd rr(n_rr);
    Eigen::VectorXd bpm_raw(n_rr);
    Eigen::VectorXd t_bpm_raw(n_rr);

    for (int i = 0; i < n_rr; ++i) {
        rr(i) = static_cast<double>(qrs[i + 1] - qrs[i]);
        bpm_raw(i) = 60.0 * fs / rr(i);

        if (cfg.use_midpoint_time) {
            t_bpm_raw(i) = (static_cast<double>(qrs[i]) + static_cast<double>(qrs[i + 1])) / 2.0 / fs;
        } else {
            t_bpm_raw(i) = static_cast<double>(qrs[i + 1]) / fs;
        }
    }

    // 保存 debug 原始数据
    result.dbg.t_bpm_raw = t_bpm_raw;
    result.dbg.bpm_raw = bpm_raw;

    // -------- 第1层：生理范围筛选 --------
    double min_rr_samples = cfg.min_rr_sec * fs;
    double max_rr_samples = cfg.max_rr_sec * fs;

    std::vector<bool> valid(n_rr, false);
    for (int i = 0; i < n_rr; ++i) {
        valid[i] = (rr(i) >= min_rr_samples) && (rr(i) <= max_rr_samples) &&
                   (bpm_raw(i) >= cfg.hr_min) && (bpm_raw(i) <= cfg.hr_max);
    }

    // -------- 第2层：局部中值一致性筛选 --------
    if (n_rr >= 5) {
        Eigen::VectorXd local_med = CalcMovMedian(bpm_raw, cfg.local_med_win);

        for (int i = 0; i < n_rr; ++i) {
            double dev_allow = std::max(cfg.max_dev_bpm, cfg.max_dev_ratio * local_med(i));
            if (std::abs(bpm_raw(i) - local_med(i)) > dev_allow) {
                valid[i] = false;
            }
        }
    }

    result.dbg.valid_mask = valid;

    // -------- 收集有效点 --------
    std::vector<double> t_valid_vec, bpm_valid_vec;
    for (int i = 0; i < n_rr; ++i) {
        if (valid[i]) {
            t_valid_vec.push_back(t_bpm_raw(i));
            bpm_valid_vec.push_back(bpm_raw(i));
        }
    }

    if (t_valid_vec.size() < 2) {
        return result;
    }

    int n_valid = static_cast<int>(t_valid_vec.size());
    Eigen::VectorXd t_bpm_valid(n_valid);
    Eigen::VectorXd bpm_valid(n_valid);
    for (int i = 0; i < n_valid; ++i) {
        t_bpm_valid(i) = t_valid_vec[i];
        bpm_valid(i) = bpm_valid_vec[i];
    }

    // -------- 插值到固定栅格 --------
    result.fhr_grid = LinearInterp(t_bpm_valid, bpm_valid, result.t_grid);

    // -------- 不允许长间隙插值 --------
    for (int i = 0; i < n_valid - 1; ++i) {
        double gap = t_bpm_valid(i + 1) - t_bpm_valid(i);
        if (gap > cfg.max_interp_gap_sec) {
            for (int j = 0; j < grid_len; ++j) {
                if (result.t_grid(j) > t_bpm_valid(i) &&
                    result.t_grid(j) < t_bpm_valid(i + 1)) {
                    result.fhr_grid(j) = NaN;
                }
            }
        }
    }

    // -------- 首尾静默期保持 NaN --------
    double first_t = t_bpm_valid(0);
    double last_t  = t_bpm_valid(n_valid - 1);
    for (int j = 0; j < grid_len; ++j) {
        if (result.t_grid(j) < first_t || result.t_grid(j) > last_t) {
            result.fhr_grid(j) = NaN;
        }
    }

    // -------- 对有限段分别做稳健平滑 --------
    result.fhr_grid = SmoothFiniteSegments(result.fhr_grid, cfg.grid_med_win, cfg.grid_mean_win);

    return result;
}

// ======================================================================
// SmoothFiniteSegments — 分段 movmedian + movmean
// ======================================================================
Eigen::VectorXd FhrGridBuilder::SmoothFiniteSegments(const Eigen::VectorXd& x,
                                                     int med_win,
                                                     int mean_win)
{
    Eigen::VectorXd y = x;
    int n = static_cast<int>(x.size());

    if (n == 0) return y;

    // 查找连续有限段
    std::vector<bool> finite_mask(n, false);
    bool has_any = false;
    for (int i = 0; i < n; ++i) {
        finite_mask[i] = std::isfinite(x(i));
        if (finite_mask[i]) has_any = true;
    }
    if (!has_any) return y;

    // 找段起止
    std::vector<int> seg_start, seg_end;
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
    if (in_seg) {
        seg_end.push_back(n - 1);
    }

    // 对每段做平滑
    for (size_t k = 0; k < seg_start.size(); ++k) {
        int s = seg_start[k];
        int e = seg_end[k];
        int seg_len = e - s + 1;

        Eigen::VectorXd seg = x.segment(s, seg_len);

        if (seg_len >= med_win) {
            seg = CalcMovMedian(seg, med_win);
        }

        if (seg_len >= mean_win) {
            // movmean
            Eigen::VectorXd smoothed(seg_len);
            int half = mean_win / 2;
            for (int i = 0; i < seg_len; ++i) {
                int left = std::max(0, i - half);
                int right = std::min(seg_len - 1, i + half);
                double sum = 0.0;
                int cnt = 0;
                for (int j = left; j <= right; ++j) {
                    if (std::isfinite(seg(j))) {
                        sum += seg(j);
                        ++cnt;
                    }
                }
                smoothed(i) = (cnt > 0) ? sum / cnt : seg(i);
            }
            seg = smoothed;
        }

        y.segment(s, seg_len) = seg;
    }

    return y;
}

// ======================================================================
// LinearInterp — 线性插值 (MATLAB interp1 'linear', extrap=NaN)
// ======================================================================
Eigen::VectorXd FhrGridBuilder::LinearInterp(const Eigen::VectorXd& t_known,
                                             const Eigen::VectorXd& v_known,
                                             const Eigen::VectorXd& t_query)
{
    const double NaN = std::numeric_limits<double>::quiet_NaN();
    int n_known = static_cast<int>(t_known.size());
    int n_query = static_cast<int>(t_query.size());
    Eigen::VectorXd result(n_query);

    int j = 0; // 当前搜索起点
    for (int i = 0; i < n_query; ++i) {
        double tq = t_query(i);

        // 超出范围 → NaN
        if (tq < t_known(0) || tq > t_known(n_known - 1)) {
            result(i) = NaN;
            continue;
        }

        // 找到 t_known[j] <= tq <= t_known[j+1]
        while (j < n_known - 2 && t_known(j + 1) < tq) {
            ++j;
        }

        double t0 = t_known(j);
        double t1 = t_known(j + 1);
        double v0 = v_known(j);
        double v1 = v_known(j + 1);

        if (std::abs(t1 - t0) < 1e-15) {
            result(i) = v0;
        } else {
            double alpha = (tq - t0) / (t1 - t0);
            result(i) = v0 + alpha * (v1 - v0);
        }
    }

    return result;
}

// ======================================================================
// CalcMovMedian — 滑动中值滤波
// ======================================================================
Eigen::VectorXd FhrGridBuilder::CalcMovMedian(const Eigen::VectorXd& x, int win)
{
    int n = static_cast<int>(x.size());
    Eigen::VectorXd result(n);
    int half = win / 2;

    for (int i = 0; i < n; ++i) {
        int left = std::max(0, i - half);
        int right = std::min(n - 1, i + half);

        std::vector<double> window_vals;
        for (int j = left; j <= right; ++j) {
            if (std::isfinite(x(j))) {
                window_vals.push_back(x(j));
            }
        }

        if (window_vals.empty()) {
            result(i) = x(i);
        } else {
            std::sort(window_vals.begin(), window_vals.end());
            int m = static_cast<int>(window_vals.size());
            if (m % 2 == 1) {
                result(i) = window_vals[m / 2];
            } else {
                result(i) = (window_vals[m / 2 - 1] + window_vals[m / 2]) / 2.0;
            }
        }
    }

    return result;
}

} // namespace OfflineSliding
DEFAULT_NAMESPACE_END

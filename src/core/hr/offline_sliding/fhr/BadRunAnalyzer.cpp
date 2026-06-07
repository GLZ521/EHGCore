/**
 * @file BadRunAnalyzer.cpp
 * @brief 坏 run 溯源分析实现
 *        (ported from analyze_bad_runs_from_bins.m)
 */

#include "core/hr/offline_sliding/fhr/BadRunAnalyzer.h"

DEFAULT_NAMESPACE_BEGIN
namespace OfflineSliding {

// ======================================================================
// Analyze — 主方法
// ======================================================================
std::vector<BadRunDetail> BadRunAnalyzer::Analyze(
    const std::vector<BinInfo>& bin_info,
    const FhrGridDebug& dbg,
    const std::vector<WinDiag>& win_diag)
{
    std::vector<BadRunDetail> results;
    if (bin_info.empty()) return results;

    int n_bin = static_cast<int>(bin_info.size());

    // -------- 标记 bad bin --------
    std::vector<bool> is_bad(n_bin, false);
    bool any_bad = false;
    for (int i = 0; i < n_bin; ++i) {
        is_bad[i] = (bin_info[i].state == BinState::Bad);
        if (is_bad[i]) any_bad = true;
    }
    if (!any_bad) return results;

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

    // -------- 原始 beat 信息 --------
    const Eigen::VectorXd& t_raw = dbg.t_bpm_raw;
    const Eigen::VectorXd& bpm_raw = dbg.bpm_raw;
    const std::vector<bool>& valid_mask = dbg.valid_mask;
    int n_beats = static_cast<int>(t_raw.size());

    // -------- 逐 run 分析 --------
    for (int r = 0; r < static_cast<int>(run_start.size()); ++r) {
        int s_bin = run_start[r];
        int e_bin = run_end[r];

        double t0 = bin_info[s_bin].t0;
        double t1 = bin_info[e_bin].t1;
        int len_bins = e_bin - s_bin + 1;
        double dur_sec = t1 - t0;

        // -------- bin 级统计 --------
        int n_raw_total = 0;
        int n_valid_total = 0;
        std::vector<double> hr_iqr_list;

        for (int b = s_bin; b <= e_bin; ++b) {
            n_raw_total += bin_info[b].n_raw;
            n_valid_total += bin_info[b].n_valid;
            hr_iqr_list.push_back(bin_info[b].hr_iqr);
        }

        double valid_ratio = (n_raw_total > 0)
            ? static_cast<double>(n_valid_total) / n_raw_total
            : 0.0;

        // -------- beat 级统计 --------
        std::vector<double> raw_bpm_run;
        std::vector<double> valid_bpm_run;
        for (int i = 0; i < n_beats; ++i) {
            if (t_raw(i) >= t0 && t_raw(i) < t1) {
                raw_bpm_run.push_back(bpm_raw(i));
                if (i < static_cast<int>(valid_mask.size()) && valid_mask[i]) {
                    valid_bpm_run.push_back(bpm_raw(i));
                }
            }
        }

        double raw_med = CalcMedian(raw_bpm_run);
        double valid_med = CalcMedian(valid_bpm_run);

        // -------- 映射到滑窗输出段 --------
        std::vector<int> overlap_idx;
        for (int k = 0; k < static_cast<int>(win_diag.size()); ++k) {
            if (std::isnan(win_diag[k].out_start_sec)) continue;

            double a0 = win_diag[k].out_start_sec;
            double a1 = win_diag[k].out_end_sec;

            // 有重叠即算相关窗
            if (!(a1 <= t0 || a0 >= t1)) {
                overlap_idx.push_back(k);
            }
        }

        std::vector<int> overlap_best;
        std::vector<int> overlap_refer;
        std::vector<int> overlap_yc;
        std::vector<int> overlap_new_qrs;
        std::vector<int> overlap_qrscf;
        std::vector<double> overlap_hr_med;
        std::vector<double> overlap_step_dur;
        std::vector<double> overlap_win_dur;

        for (int idx : overlap_idx) {
            const auto& wd = win_diag[idx];
            overlap_best.push_back(wd.best_idx);
            overlap_refer.push_back(wd.refer_count);
            overlap_yc.push_back(wd.yc_count);
            overlap_new_qrs.push_back(wd.new_qrs_count);
            overlap_qrscf.push_back(wd.qrscf_count);
            overlap_hr_med.push_back(wd.hr_med);
            overlap_step_dur.push_back(wd.out_end_sec - wd.out_start_sec);
            overlap_win_dur.push_back(wd.win_end_sec - wd.win_start_sec);
        }

        int best_switch_count = 0;
        if (!overlap_best.empty()) {
            for (int i = 1; i < static_cast<int>(overlap_best.size()); ++i) {
                if (overlap_best[i] != overlap_best[i - 1]) {
                    ++best_switch_count;
                }
            }
        }

        // -------- 启发式归因 --------
        std::string cause = InferCause(
            t0, len_bins, valid_ratio, hr_iqr_list,
            overlap_idx, overlap_best, overlap_refer, overlap_yc,
            overlap_new_qrs, overlap_qrscf, overlap_hr_med,
            overlap_step_dur, overlap_win_dur);

        // -------- 组装结构体 --------
        BadRunDetail one;
        one.run_id = r;
        one.bin_start = s_bin;
        one.bin_end = e_bin;
        one.t0 = t0;
        one.t1 = t1;
        one.dur_sec = dur_sec;
        one.len_bins = len_bins;

        one.n_raw = n_raw_total;
        one.n_valid = n_valid_total;
        one.valid_ratio = valid_ratio;
        one.raw_med = raw_med;
        one.valid_med = valid_med;
        one.bin_hr_iqr_med = CalcMedian(hr_iqr_list);

        one.overlap_win_idx = overlap_idx;
        one.best_idx_seq = overlap_best;
        one.best_switch_count = best_switch_count;

        one.refer_count_seq = overlap_refer;
        one.yc_count_seq = overlap_yc;
        one.new_qrs_seq = overlap_new_qrs;
        one.qrscf_count_seq = overlap_qrscf;
        one.hr_med_seq = overlap_hr_med;

        one.cause = cause;
        results.push_back(one);
    }

    return results;
}

// ======================================================================
// InferCause — 启发式归因 (8 种原因, 按优先级)
// ======================================================================
std::string BadRunAnalyzer::InferCause(
    double t0,
    int len_bins,
    double valid_ratio,
    const std::vector<double>& hr_iqr_list,
    const std::vector<int>& overlap_idx,
    const std::vector<int>& overlap_best,
    const std::vector<int>& overlap_refer,
    const std::vector<int>& overlap_yc,
    const std::vector<int>& overlap_new_qrs,
    const std::vector<int>& overlap_qrscf,
    const std::vector<double>& overlap_hr_med,
    const std::vector<double>& overlap_step_dur,
    const std::vector<double>& overlap_win_dur)
{
    const double NaN = std::numeric_limits<double>::quiet_NaN();
    double med_iqr = CalcMedian(hr_iqr_list);

    // =========================================================
    // 1) 启动期 / 首窗重叠不足
    // =========================================================
    if (t0 < 60.0 || static_cast<int>(overlap_idx.size()) <= 1) {
        return "startup_warmup_or_initial_silence";
    }

    // =========================================================
    // 2) 长时质量塌陷
    // =========================================================
    if (len_bins >= 3 && valid_ratio < 0.35) {
        return "long_quality_collapse";
    }

    // =========================================================
    // 3) 源切换
    // =========================================================
    if (!overlap_best.empty()) {
        // 计算 unique count
        std::vector<int> unique_best = overlap_best;
        std::sort(unique_best.begin(), unique_best.end());
        unique_best.erase(std::unique(unique_best.begin(), unique_best.end()), unique_best.end());

        int switch_count = 0;
        for (int i = 1; i < static_cast<int>(overlap_best.size()); ++i) {
            if (overlap_best[i] != overlap_best[i - 1]) ++switch_count;
        }

        if (static_cast<int>(unique_best.size()) >= 2 && switch_count >= 1) {
            return "source_switching";
        }
    }

    // =========================================================
    // 4) refer 不稳 / 候选节律支持差
    // =========================================================
    if (!overlap_refer.empty()) {
        double refer_med = SafeMedianInt(overlap_refer);
        int refer_min = *std::min_element(overlap_refer.begin(), overlap_refer.end());

        if (refer_min <= 1 || refer_med < 2.0) {
            return "refer_poor_or_unstable";
        }
    }

    // =========================================================
    // 5) 局部QRS掉点 / 边界损失
    //    比较"每秒QRS率"，而不是直接比较数量
    // =========================================================
    if (!overlap_new_qrs.empty() && !overlap_qrscf.empty() &&
        !overlap_step_dur.empty() && !overlap_win_dur.empty()) {

        constexpr double kEps = 1e-15;
        std::vector<double> step_rate(overlap_new_qrs.size());
        std::vector<double> win_rate(overlap_qrscf.size());

        for (size_t i = 0; i < overlap_new_qrs.size(); ++i) {
            step_rate[i] = overlap_new_qrs[i] / std::max(overlap_step_dur[i], kEps);
        }
        for (size_t i = 0; i < overlap_qrscf.size(); ++i) {
            win_rate[i] = overlap_qrscf[i] / std::max(overlap_win_dur[i], kEps);
        }

        double step_rate_med = CalcMedian(step_rate);
        double win_rate_med = CalcMedian(win_rate);

        if (valid_ratio < 0.60 && step_rate_med < 0.75 * win_rate_med) {
            return "local_dropout_or_boundary_loss";
        }
    }

    // =========================================================
    // 6) 稳定状态偏移 / 可能真实生理变化
    // =========================================================
    if (valid_ratio > 0.80 && std::isfinite(med_iqr) && med_iqr < 8.0) {
        if (!overlap_best.empty()) {
            std::vector<int> unique_best = overlap_best;
            std::sort(unique_best.begin(), unique_best.end());
            unique_best.erase(std::unique(unique_best.begin(), unique_best.end()), unique_best.end());
            if (unique_best.size() == 1) {
                return "stable_state_shift_or_possible_physiology";
            }
        }
    }

    // =========================================================
    // 7) 散乱型局部不稳
    // =========================================================
    if (std::isfinite(med_iqr) && med_iqr > 15.0) {
        return "hr_scatter_high";
    }

    // =========================================================
    // 8) 候选池过小
    // =========================================================
    if (!overlap_yc.empty()) {
        if (SafeMedianInt(overlap_yc) < 5.0) {
            return "candidate_pool_too_small";
        }
    }

    return "mixed";
}

// ======================================================================
// SafeMedian / SafeMedianInt / SafeMinInt / CalcMedian
// ======================================================================
double BadRunAnalyzer::SafeMedian(const std::vector<double>& v)
{
    if (v.empty()) return std::numeric_limits<double>::quiet_NaN();
    return CalcMedian(v);
}

double BadRunAnalyzer::SafeMedianInt(const std::vector<int>& v)
{
    if (v.empty()) return std::numeric_limits<double>::quiet_NaN();
    std::vector<double> dv(v.begin(), v.end());
    return CalcMedian(dv);
}

double BadRunAnalyzer::SafeMinInt(const std::vector<int>& v)
{
    if (v.empty()) return std::numeric_limits<double>::quiet_NaN();
    return static_cast<double>(*std::min_element(v.begin(), v.end()));
}

double BadRunAnalyzer::CalcMedian(const std::vector<double>& data)
{
    // omit NaN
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

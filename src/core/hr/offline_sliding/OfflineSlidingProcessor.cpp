/**
 * @file OfflineSlidingProcessor.cpp
 * @brief 顶层滑窗处理器实现
 */

#include "core/hr/offline_sliding/OfflineSlidingProcessor.h"
#include "core/hr/offline_sliding/DebugDumpControl.h"
#include "core/hr/offline_sliding/WindowDebugContext.h"
#include "core/hr/offline_sliding/debug_dump.h"

#include "core/config/EHGCoreConfig.h"
#include "core/common/logger.h"

#include <Eigen/Dense>

#include <vector>
#include <cmath>
#include <algorithm>
#include <numeric>
#include <limits>
#include <chrono>
#include <sstream>
#include <iostream>
#include <iomanip>

DEFAULT_NAMESPACE_BEGIN
namespace OfflineSliding {

FhrGridConfig OfflineSlidingProcessor::GetFhrGridConfig()
{
    FhrGridConfig cfg;
    cfg.hr_min             = 100.0;
    cfg.hr_max             = 180.0;
    cfg.min_rr_sec         = 0.25;
    cfg.max_rr_sec         = 0.65;
    cfg.local_med_win      = 5;
    cfg.max_dev_bpm        = 18.0;
    cfg.max_dev_ratio      = 0.15;
    cfg.max_interp_gap_sec = 1.8;
    cfg.grid_med_win       = 3;
    cfg.grid_mean_win      = 3;
    cfg.use_midpoint_time  = true;
    cfg.out_fs             = 4.0;
    return cfg;
}

FhrBinConfig OfflineSlidingProcessor::GetBinConfig() const
{
    FhrBinConfig cfg;
    cfg.bin_sec                =
        (fs_ > 0 && off_step_ > 0)
        ? (static_cast<double>(off_step_) / static_cast<double>(fs_))
        : kDefaultStepLenSec;
    cfg.min_valid_count_good   = 18;
    cfg.min_valid_count_suspect = 10;
    cfg.min_valid_ratio_good   = 0.72;
    cfg.min_valid_ratio_suspect = 0.45;
    cfg.iqr_good_bpm           = 8.0;
    cfg.iqr_suspect_bpm        = 14.0;
    cfg.good_dev_bpm           = 10.0;
    cfg.suspect_dev_bpm        = 18.0;
    cfg.suspect_blend_alpha    = 0.70;
    cfg.max_hold_bad_bins      = 1;
    cfg.fill_short_hole_sec    = 2.0;
    return cfg;
}

FhrBridgeConfig OfflineSlidingProcessor::GetBridgeConfig()
{
    FhrBridgeConfig cfg;
    cfg.enable_bridge       = true;
    cfg.max_bridge_bins     = 2;
    cfg.max_bridge_dev_bpm  = 8.0;
    cfg.smooth_after_bridge = false;
    return cfg;
}

FhrScatterConfig OfflineSlidingProcessor::GetScatterConfig()
{
    FhrScatterConfig cfg;
    cfg.enable_scatter_repair = true;
    cfg.anchor_min_pts        = 3;
    cfg.anchor_dev_bpm        = 10.0;
    cfg.replace_dev_bpm       = 12.0;
    cfg.max_repair_bins       = 2;
    return cfg;
}

// ============================================================
//  工具函数实现
// ============================================================

struct SourceDiag {
    int src_idx = -1;

    double select_score = 0.0;

    int qrs_count = 0;
    double bpm = std::numeric_limits<double>::quiet_NaN();
    double rr_med_sample = std::numeric_limits<double>::quiet_NaN();
    double rr_med_sec = std::numeric_limits<double>::quiet_NaN();
    double rr_cv = std::numeric_limits<double>::quiet_NaN();

    int near_maternal_count = 0;
    double maternal_overlap_ratio = 0.0;

    double prev_bpm_dev = std::numeric_limits<double>::quiet_NaN();

    bool bpm_in_fetal_range = false;
    bool maternal_like = false;
    bool suspect = false;
};

double OfflineSlidingProcessor::SafeCorr(const Eigen::VectorXd& x,
                                         const Eigen::VectorXd& y)
{
    if (x.size() != y.size() || x.size() < 3) {
        return 1.0;
    }

    Eigen::VectorXd xc = x.array() - x.mean();
    Eigen::VectorXd yc = y.array() - y.mean();

    double den = xc.norm() * yc.norm();
    if (den < 1e-15) {
        return 1.0;
    }
    return xc.dot(yc) / den;
}

double OfflineSlidingProcessor::SafeRms(const Eigen::VectorXd& x)
{
    if (x.size() == 0) return 0.0;
    return std::sqrt(x.squaredNorm() / static_cast<double>(x.size()));
}

static double MedianOfVector(std::vector<double> v)
{
    if (v.empty()) {
        return std::numeric_limits<double>::quiet_NaN();
    }

    size_t mid = v.size() / 2;
    std::nth_element(v.begin(), v.begin() + mid, v.end());
    double med = v[mid];

    if (v.size() % 2 == 0) {
        auto max_it = std::max_element(v.begin(), v.begin() + mid);
        med = 0.5 * (*max_it + med);
    }

    return med;
}

static void FillQrsRhythmDiag(SourceDiag& d,
    const std::vector<int>& qrs,
    int fs)
{
d.qrs_count = static_cast<int>(qrs.size());

if (qrs.size() < 3 || fs <= 0) {
return;
}

std::vector<int> q = qrs;
std::sort(q.begin(), q.end());
q.erase(std::unique(q.begin(), q.end()), q.end());

if (q.size() < 3) {
d.qrs_count = static_cast<int>(q.size());
return;
}

d.qrs_count = static_cast<int>(q.size());

std::vector<double> rr;
rr.reserve(q.size() - 1);

for (size_t i = 1; i < q.size(); ++i) {
int diff = q[i] - q[i - 1];
if (diff > 0) {
rr.push_back(static_cast<double>(diff));
}
}

if (rr.empty()) {
return;
}

d.rr_med_sample = MedianOfVector(rr);
d.rr_med_sec = d.rr_med_sample / static_cast<double>(fs);

if (std::isfinite(d.rr_med_sec) && d.rr_med_sec > 1e-12) {
d.bpm = 60.0 / d.rr_med_sec;
}

double mean_rr = std::accumulate(rr.begin(), rr.end(), 0.0) / rr.size();
double var_rr = 0.0;
for (double x : rr) {
double e = x - mean_rr;
var_rr += e * e;
}
var_rr /= static_cast<double>(rr.size());

if (mean_rr > 1e-12) {
d.rr_cv = std::sqrt(var_rr) / mean_rr;
}

d.bpm_in_fetal_range =
std::isfinite(d.bpm) &&
d.bpm >= 100.0 &&
d.bpm <= 180.0;
}

static void FillMaternalOverlapDiag(SourceDiag& d,
    const std::vector<int>& qrs_f,
    const std::vector<int>& qrs_m,
    int fs,
    double tol_sec){
    d.near_maternal_count = 0;
    d.maternal_overlap_ratio = 0.0;
    d.maternal_like = false;

    if (qrs_f.empty() || qrs_m.empty() || fs <= 0) {
    return;
    }

    std::vector<int> qm = qrs_m;
    std::sort(qm.begin(), qm.end());
    qm.erase(std::unique(qm.begin(), qm.end()), qm.end());

    const int tol = static_cast<int>(std::round(tol_sec * fs));

    for (int qf : qrs_f) {
    auto it = std::lower_bound(qm.begin(), qm.end(), qf);

    int best_dist = std::numeric_limits<int>::max();

    if (it != qm.end()) {
    best_dist = std::min(best_dist, std::abs(*it - qf));
    }
    if (it != qm.begin()) {
    auto it_prev = std::prev(it);
    best_dist = std::min(best_dist, std::abs(*it_prev - qf));
    }

    if (best_dist <= tol) {
    d.near_maternal_count++;
    }
    }

    d.maternal_overlap_ratio =
    static_cast<double>(d.near_maternal_count) /
    static_cast<double>(qrs_f.size());

    d.maternal_like = d.maternal_overlap_ratio >= 0.35;
}

std::vector<int> OfflineSlidingProcessor::RemoveTooCloseQrs(
    const std::vector<int>& qrs_in,
    int fs,
    double min_rr_sec)
{
    if (qrs_in.empty()) return {};

    // 先排序去重
    std::vector<int> sorted = qrs_in;
    std::sort(sorted.begin(), sorted.end());
    sorted.erase(std::unique(sorted.begin(), sorted.end()), sorted.end());

    int min_rr = static_cast<int>(std::round(min_rr_sec * fs));

    std::vector<int> result;
    result.reserve(sorted.size());
    result.push_back(sorted[0]);

    for (size_t i = 1; i < sorted.size(); ++i) {
        if (sorted[i] - result.back() >= min_rr) {
            result.push_back(sorted[i]);
        }
    }
    return result;
}

void OfflineSlidingProcessor::ForceBridgePendingRejectedSegments(
    const std::vector<RejectedFetalSegment>& rejected_segments,
    const Eigen::VectorXd& t_grid,
    Eigen::VectorXd& fhr_grid,
    std::vector<bool>& bridge_mask,
    int fs)
{
    if (rejected_segments.empty()) {
        return;
    }

    if (t_grid.size() == 0 || fhr_grid.size() != t_grid.size()) {
        return;
    }

    if (bridge_mask.size() != static_cast<size_t>(t_grid.size())) {
        bridge_mask.assign(static_cast<size_t>(t_grid.size()), false);
    }

    const int N = static_cast<int>(t_grid.size());

    for (const auto& seg : rejected_segments) {
        const double s_sec = static_cast<double>(seg.start_sample) / static_cast<double>(fs);
        const double e_sec = static_cast<double>(seg.end_sample) / static_cast<double>(fs);

        std::vector<int> idx;
        for (int i = 0; i < N; ++i) {
            const double t = t_grid(i);
            if (t >= s_sec && t < e_sec) {
                idx.push_back(i);
            }
        }

        if (idx.empty()) {
            LOGGER_WARN(
                "[PENDING_REJECT_FORCE_BRIDGE_SKIP] win={} range=[{:.3f},{:.3f}) reason=no_grid_points",
                seg.win_id,
                s_sec,
                e_sec
            );
            continue;
        }

        const int first = idx.front();
        const int last  = idx.back();

        int left = first - 1;
        while (left >= 0 && !std::isfinite(fhr_grid(left))) {
            --left;
        }

        int right = last + 1;
        while (right < N && !std::isfinite(fhr_grid(right))) {
            ++right;
        }

        if (left < 0 || right >= N) {
            LOGGER_WARN(
                "[PENDING_REJECT_FORCE_BRIDGE_SKIP] win={} range=[{:.3f},{:.3f}) "
                "reason=no_anchor left={} right={} N={}",
                seg.win_id,
                s_sec,
                e_sec,
                left,
                right,
                N
            );
            continue;
        }

        const double t_left = t_grid(left);
        const double t_right = t_grid(right);
        const double y_left = fhr_grid(left);
        const double y_right = fhr_grid(right);

        if (!std::isfinite(y_left) || !std::isfinite(y_right) || t_right <= t_left) {
            LOGGER_WARN(
                "[PENDING_REJECT_FORCE_BRIDGE_SKIP] win={} range=[{:.3f},{:.3f}) "
                "reason=invalid_anchor y_left={:.3f} y_right={:.3f}",
                seg.win_id,
                s_sec,
                e_sec,
                y_left,
                y_right
            );
            continue;
        }

        for (int i : idx) {
            const double alpha = (t_grid(i) - t_left) / (t_right - t_left);
            fhr_grid(i) = y_left + alpha * (y_right - y_left);
            bridge_mask[static_cast<size_t>(i)] = true;
        }

        LOGGER_INFO(
            "[PENDING_REJECT_FORCE_BRIDGE_OK] win={} range=[{:.3f},{:.3f}) "
            "grid_count={} left_idx={} right_idx={} left=({:.3f},{:.3f}) right=({:.3f},{:.3f})",
            seg.win_id,
            s_sec,
            e_sec,
            static_cast<int>(idx.size()),
            left,
            right,
            t_left,
            y_left,
            t_right,
            y_right
        );
    }
}



std::vector<int> OfflineSlidingProcessor::ExtractLocalQrsRangeToGlobal(
    const std::vector<int>& qrs_local,
    int win_start_0b,
    int local_start,
    int local_end_exclusive) const
{
    std::vector<int> out;

    if (fs_ <= 0 || off_win_ <= 0) {
        return out;
    }

    local_start = std::max(0, local_start);
    local_end_exclusive = std::min(off_win_, local_end_exclusive);

    if (local_end_exclusive <= local_start) {
        return out;
    }

    out.reserve(qrs_local.size());

    for (int pos : qrs_local) {
        if (pos < 0 || pos >= off_win_) {
            continue;
        }

        if (pos >= local_start && pos < local_end_exclusive) {
            out.push_back(win_start_0b + pos);
        }
    }

    std::sort(out.begin(), out.end());
    out.erase(std::unique(out.begin(), out.end()), out.end());

    return out;
}

void OfflineSlidingProcessor::TryOverlapRescueFromCurrentWindow(
    int focus_win_id,
    int win_start_0b,
    const std::vector<int>& qrscf_local)
{
    if (rejected_fetal_segments_.empty()) {
        return;
    }

    if (qrscf_local.empty()) {
        return;
    }

    if (off_win_ <= 0 || off_step_ <= 0 || fs_ <= 0) {
        return;
    }

    /**
     * 当前窗倒数第二个 step。
     *
     * 30s 窗、5s 步长时：
     * 当前窗 local [20s, 25s)
     *
     * 它对应上一窗的输出段：
     * 上一窗 global [25s, 30s)
     */
    const int rescue_local_start = off_win_ - 2 * off_step_;
    const int rescue_local_end   = off_win_ - off_step_;

    if (rescue_local_start < 0 || rescue_local_end <= rescue_local_start) {
        return;
    }

    const int rescue_global_start = win_start_0b + rescue_local_start;
    const int rescue_global_end   = win_start_0b + rescue_local_end;

    std::vector<int> rescue_qrs_global = ExtractLocalQrsRangeToGlobal(
        qrscf_local,
        win_start_0b,
        rescue_local_start,
        rescue_local_end
    );

    if (rescue_qrs_global.empty()) {
        return;
    }

    std::vector<QrsRejectedSegment> rescue_targets;
    std::vector<RejectedFetalSegment> still_pending;
    std::vector<RejectedFetalSegment> rescue_target_origin;

    for (const auto& seg : rejected_fetal_segments_) {
        /**
         * 只救和当前窗倒数第二段完全对应的 rejected 段。
         *
         * 正常情况下：
         * seg.start_sample == rescue_global_start
         * seg.end_sample   == rescue_global_end
         */
        const bool matched =
            (seg.start_sample == rescue_global_start &&
             seg.end_sample   == rescue_global_end);

             if (matched) {
                QrsRejectedSegment target;
                target.bin_index = seg.win_id;
                target.t_start_sec = static_cast<double>(seg.start_sample) / static_cast<double>(fs_);
                target.t_end_sec   = static_cast<double>(seg.end_sample)   / static_cast<double>(fs_);
            
                if (seg.maternal_like) {
                    target.reason = "maternal_like";
                } else {
                    target.reason = "rejected_fetal_segment";
                }
            
                rescue_targets.push_back(target);
                rescue_target_origin.push_back(seg);
            } else {
                still_pending.push_back(seg);
            }
    }

    if (rescue_targets.empty()) {
        return;
    }

    QrsOverlapRescueConfig rescue_cfg;
    rescue_cfg.verbose = true;

    rescue_cfg.fetal_hr_min = 100.0;
    rescue_cfg.fetal_hr_max = 180.0;

    rescue_cfg.rr_min_sec = 0.25;
    rescue_cfg.rr_max_sec = 0.65;
    rescue_cfg.max_bad_rr_allowed = 1;

    /**
     * 5s 内胎心 100-180 bpm 理论上约 8-15 个点。
     * 这里第一版放宽一点。
     */
    rescue_cfg.min_qrs_in_bin = 5;
    rescue_cfg.max_qrs_in_bin = 18;

    rescue_cfg.max_rr_cv = 0.40;
    rescue_cfg.max_bpm_jump = 35.0;

    rescue_cfg.maternal_overlap_tol_sec = 0.06;
    rescue_cfg.max_maternal_overlap = 0.35;

    rescue_cfg.fetal_min_dist_sec = 0.20;

    /**
     * 第一版建议保留母心重叠检查。
     * 但如果你发现真实胎心和母心偶然接近导致误杀，可以先临时关闭。
     */
    rescue_cfg.enable_maternal_overlap_check = true;
    rescue_cfg.enable_context_bpm_check = true;
    rescue_cfg.enable_rr_cv_check = true;
    rescue_cfg.enable_bpm_range_check = true;

    auto rescue_result = QrsOverlapRescue::Rescue(
        rescue_targets,
        qrs_global_,
        rescue_qrs_global,
        qrs_maternal_global_,
        fs_,
        rescue_cfg
    );

    qrs_global_ = rescue_result.qrs_after_rescue;

    for (const auto& rec : rescue_result.segments) {
        overlap_rescue_history_.push_back(rec);

        LOGGER_INFO(
            "[OVERLAP_RESCUE_RESULT] current_win={} target_win={} "
            "range=[{:.3f},{:.3f}) reason={} old_count={} rescue_count={} final_count={} "
            "old_bpm={:.3f} rescue_bpm={:.3f} context_bpm={:.3f} "
            "rr_cv={:.4f} maternal_overlap={:.3f} status={}",
            focus_win_id,
            rec.bin_index,
            rec.t_start_sec,
            rec.t_end_sec,
            rec.reason,
            static_cast<int>(rec.old_qrs.size()),
            static_cast<int>(rec.rescue_qrs.size()),
            static_cast<int>(rec.final_qrs.size()),
            rec.old_bpm,
            rec.rescue_bpm,
            rec.context_bpm,
            rec.rr_cv,
            rec.maternal_overlap,
            QrsOverlapRescue::StatusToString(rec.status)
        );
    }

    /**
     * rescue 成功的段不再 pending。
     * rescue 失败的段继续放回 rejected_fetal_segments_，
     * 后面 RunPostProcessing 仍然可以把它交给 RR bridge。
     */
     for (size_t i = 0; i < rescue_result.segments.size(); ++i) {
        const auto& rec = rescue_result.segments[i];
    
        if (rec.status != QrsRescueStatus::RescuedByNextWindow) {
            if (i < rescue_target_origin.size()) {
                still_pending.push_back(rescue_target_origin[i]);
            } else {
                RejectedFetalSegment failed;
                failed.win_id = rec.bin_index;
                failed.start_sample = static_cast<int>(std::round(rec.t_start_sec * fs_));
                failed.end_sample   = static_cast<int>(std::round(rec.t_end_sec   * fs_));
                failed.raw_count = static_cast<int>(rec.old_qrs.size());
                failed.raw_bpm = rec.old_bpm;
                failed.raw_overlap = rec.maternal_overlap;
                failed.maternal_like = (rec.status == QrsRescueStatus::FailedMaternalLike);
                still_pending.push_back(failed);
            }
        }
    }

    rejected_fetal_segments_ = still_pending;

    qrs_global_ = RemoveTooCloseQrs(qrs_global_, fs_, 0.2);

    LOGGER_INFO(
        "[OVERLAP_RESCUE_SUMMARY] current_win={} rescue_global_range=[{:.3f},{:.3f}) "
        "candidate_count={} target_count={} success={} failed={} qrs_global_after={}",
        focus_win_id,
        static_cast<double>(rescue_global_start) / fs_,
        static_cast<double>(rescue_global_end) / fs_,
        static_cast<int>(rescue_qrs_global.size()),
        static_cast<int>(rescue_targets.size()),
        rescue_result.rescue_success_count,
        rescue_result.rescue_failed_count,
        static_cast<int>(qrs_global_.size())
    );
}

// 第一版诊断，先判断当前 sw_result.qrscf 是否母心样。
static std::vector<SourceDiag> BuildSourceDiagLite(
    const Eigen::MatrixXd& yt1,
    const std::vector<int>& qrscf,
    const std::vector<int>& qrsM,
    int fs,
    int expected_len,
    double prev_stable_bpm)
{
    std::vector<SourceDiag> diags;

    if (yt1.size() == 0 || fs <= 0) {
        return diags;
    }

    Eigen::MatrixXd Y;
    if (yt1.cols() == expected_len) {
        Y = yt1;
    } else if (yt1.rows() == expected_len) {
        Y = yt1.transpose();
    } else {
        return diags;
    }

    const int n_src = static_cast<int>(Y.rows());
    const int N = static_cast<int>(Y.cols());
    const int half_win = static_cast<int>(std::round(0.03 * fs));

    std::vector<int> valid_qrs;
    for (int q : qrscf) {
        if (q >= 0 && q < N) {
            valid_qrs.push_back(q);
        }
    }

    diags.reserve(n_src);

    for (int i = 0; i < n_src; ++i) {
        SourceDiag d;
        d.src_idx = i;

        Eigen::VectorXd x = Y.row(i).transpose();

        std::vector<double> tmp(x.data(), x.data() + x.size());
        double med = MedianOfVector(tmp);
        if (std::isfinite(med)) {
            x.array() -= med;
        }

        double peak_score = 0.0;
        if (!valid_qrs.empty()) {
            for (int q : valid_qrs) {
                int s = std::max(0, q - half_win);
                int e = std::min(N - 1, q + half_win);

                double mx = x(s);
                double mn = x(s);
                for (int j = s + 1; j <= e; ++j) {
                    mx = std::max(mx, x(j));
                    mn = std::min(mn, x(j));
                }

                peak_score += std::max(std::abs(mx), std::abs(mn));
            }

            peak_score /= static_cast<double>(valid_qrs.size());
        }

        std::vector<double> abs_x(x.size());
        for (int j = 0; j < x.size(); ++j) {
            abs_x[j] = std::abs(x(j));
        }

        double noise_score = MedianOfVector(abs_x) + 1e-15;
        d.select_score = peak_score / noise_score;

        FillQrsRhythmDiag(d, valid_qrs, fs);
        FillMaternalOverlapDiag(d, valid_qrs, qrsM, fs, 0.06);

        if (std::isfinite(prev_stable_bpm) && std::isfinite(d.bpm)) {
            d.prev_bpm_dev = std::abs(d.bpm - prev_stable_bpm);
        }

        d.suspect =
            (!d.bpm_in_fetal_range) ||
            d.maternal_like ||
            (std::isfinite(d.prev_bpm_dev) && d.prev_bpm_dev > 25.0);

        diags.push_back(d);
    }

    std::sort(diags.begin(), diags.end(),
              [](const SourceDiag& a, const SourceDiag& b) {
                  return a.select_score > b.select_score;
              });

    return diags;
}

// ============================================================
//  SelectBestFecg — 从 yt1 选最佳单通道 (ported from select_best_fecg_from_yt1)
// ============================================================

Eigen::VectorXd OfflineSlidingProcessor::SelectBestFecg(
    const Eigen::MatrixXd& yt1,
    const std::vector<int>& qrscf,
    int fs,
    int expected_len,
    int& best_idx)
{
    best_idx = -1;

    if (yt1.size() == 0) {
        return Eigen::VectorXd();
    }

    // 统一为 [n_src x N] 形状
    Eigen::MatrixXd Y;
    if (yt1.cols() == expected_len) {
        Y = yt1;
    } else if (yt1.rows() == expected_len) {
        Y = yt1.transpose();
    } else {
        // 尝试单行向量
        if (yt1.rows() == 1 && yt1.cols() == expected_len) {
            Y = yt1;
        } else if (yt1.cols() == 1 && yt1.rows() == expected_len) {
            Y = yt1.transpose();
        } else {
            LOGGER_WARN("SelectBestFecg: yt1 shape mismatch, rows={}, cols={}, expected_len={}",
                        yt1.rows(), yt1.cols(), expected_len);
            return Eigen::VectorXd();
        }
    }

    int n_src = static_cast<int>(Y.rows());
    int N     = static_cast<int>(Y.cols());

    // 过滤有效 QRS 位置 (0-based, 范围 [0, N-1])
    std::vector<int> valid_qrs;
    valid_qrs.reserve(qrscf.size());
    for (int pos : qrscf) {
        if (pos >= 0 && pos < N) {
            valid_qrs.push_back(pos);
        }
    }

    // -------- 无 QRS 退化模式: 选能量稳定路 --------
    if (valid_qrs.empty()) {
        double best_score = -std::numeric_limits<double>::infinity();
        Eigen::VectorXd best_fecg;

        for (int i = 0; i < n_src; ++i) {
            Eigen::VectorXd x = Y.row(i).transpose();
            double med = 0.0;
            {
                std::vector<double> tmp(x.data(), x.data() + x.size());
                std::nth_element(tmp.begin(), tmp.begin() + tmp.size() / 2, tmp.end());
                med = tmp[tmp.size() / 2];
            }
            x.array() -= med;

            double rms = SafeRms(x);
            // MAD (median absolute deviation)
            std::vector<double> abs_x(x.size());
            for (int j = 0; j < x.size(); ++j) {
                abs_x[j] = std::abs(x(j));
            }
            std::nth_element(abs_x.begin(), abs_x.begin() + abs_x.size() / 2, abs_x.end());
            double mad = abs_x[abs_x.size() / 2] + 1e-15;

            double score = rms / mad;
            if (score > best_score) {
                best_score = score;
                best_fecg  = x;
                best_idx   = i;
            }
        }
        return best_fecg;
    }

    // -------- 有 QRS 模式: 用峰附近强度/全局波动评分 --------
    int half_win = static_cast<int>(std::round(0.03 * fs));   // 30 ms
    double best_score = -std::numeric_limits<double>::infinity();
    Eigen::VectorXd best_fecg;

    for (int i = 0; i < n_src; ++i) {
        Eigen::VectorXd x = Y.row(i).transpose();
        // 减中值
        {
            std::vector<double> tmp(x.data(), x.data() + x.size());
            std::nth_element(tmp.begin(), tmp.begin() + tmp.size() / 2, tmp.end());
            x.array() -= tmp[tmp.size() / 2];
        }

        std::vector<double> local_amp(valid_qrs.size(), 0.0);
        std::vector<double> local_sign(valid_qrs.size(), 0.0);

        for (size_t k = 0; k < valid_qrs.size(); ++k) {
            int s = std::max(0, valid_qrs[k] - half_win);
            int e = std::min(N - 1, valid_qrs[k] + half_win);

            double mx = x(s);
            double mn = x(s);
            for (int j = s + 1; j <= e; ++j) {
                if (x(j) > mx) mx = x(j);
                if (x(j) < mn) mn = x(j);
            }

            if (std::abs(mx) >= std::abs(mn)) {
                local_amp[k]  = std::abs(mx);
                local_sign[k] = (mx > 0) ? 1.0 : ((mx < 0) ? -1.0 : 0.0);
            } else {
                local_amp[k]  = std::abs(mn);
                local_sign[k] = (mn > 0) ? 1.0 : ((mn < 0) ? -1.0 : 0.0);
            }
        }

        // peak_score = mean(local_amp)
        double peak_score = 0.0;
        for (double a : local_amp) peak_score += a;
        peak_score /= static_cast<double>(local_amp.size());

        // noise_score = MAD + eps
        std::vector<double> abs_x(x.size());
        for (int j = 0; j < x.size(); ++j) abs_x[j] = std::abs(x(j));
        std::nth_element(abs_x.begin(), abs_x.begin() + abs_x.size() / 2, abs_x.end());
        double noise_score = abs_x[abs_x.size() / 2] + 1e-15;

        double score = peak_score / noise_score;

        if (score > best_score) {
            best_score = score;
            best_idx   = i;
            best_fecg  = x;

            // 极性粗统一: 让 QRS 附近平均为正
            double sign_sum = 0.0;
            for (double s : local_sign) sign_sum += s;
            if (sign_sum < 0.0) {
                best_fecg = -best_fecg;
            }
        }
    }

    return best_fecg;
}

// ============================================================
//  AlignToPrevWindow — 窗间极性 + 尺度对齐
// ============================================================

void OfflineSlidingProcessor::AlignToPrevWindow(
    Eigen::VectorXd& fecg_win,
    const Eigen::VectorXd& prev_step_fecg,
    int win_len_samples,
    int step_samples)
{
    if (prev_step_fecg.size() == 0) {
        return;
    }
    if (win_len_samples < 2 * step_samples) {
        return;
    }

    // 当前窗中"倒数第二个 step" 的区间
    int ref_start = win_len_samples - 2 * step_samples;   // 0-based
    int ref_end   = win_len_samples - step_samples - 1;   // inclusive
    int ref_len   = ref_end - ref_start + 1;

    Eigen::VectorXd curr_ref = fecg_win.segment(ref_start, ref_len);

    // 取两者末尾对齐的公共长度
    int L = static_cast<int>(std::min(static_cast<long long>(curr_ref.size()),
                                      static_cast<long long>(prev_step_fecg.size())));
    Eigen::VectorXd cr = curr_ref.tail(L);
    Eigen::VectorXd pr = prev_step_fecg.tail(L);

    double c = SafeCorr(pr, cr);

    if (c < 0.0) {
        fecg_win = -fecg_win;
        cr = -cr;
    }

    double rms_prev = SafeRms(pr);
    double rms_curr = SafeRms(cr);
    double g = rms_prev / std::max(rms_curr, 1e-15);

    if (std::isfinite(g) && g > 0.0) {
        fecg_win *= g;
    }
}

// ============================================================
//  Init — 初始化增量处理状态 (流式, 无需预知总长度)
// ============================================================

void OfflineSlidingProcessor::Init(int fs)
{
    fs_ = fs;

    // 从 EHGCoreConfig 读取窗长/步长 (优先样本数, 回退秒配置)
    int cfg_win_samples = 0;
    int cfg_step_samples = 0;
    win_sec_ = kDefaultWinLenSec;
    step_sec_ = kDefaultStepLenSec;
    try {
        auto& cfg = EHGCoreConfig::GetInstance();
        cfg_win_samples = cfg.GetOfflineAnalysisSingleChannelSignalWindowsSize();
        cfg_step_samples = cfg.GetOfflineAnalysisSingleChannelSignalStepSize();
        win_sec_ = cfg.GetOfflineSlidingWinSec();
        step_sec_ = cfg.GetOfflineSlidingStepSec();
    } catch (...) {
        // Config 未初始化, 使用默认值
    }

    if (cfg_win_samples > 0 && cfg_step_samples > 0) {
        off_win_ = cfg_win_samples;
        off_step_ = cfg_step_samples;
        if (fs_ > 0) {
            win_sec_ = static_cast<double>(off_win_) / static_cast<double>(fs_);
            step_sec_ = static_cast<double>(off_step_) / static_cast<double>(fs_);
        }
    } else {
        off_win_  = static_cast<int>(std::round(win_sec_ * fs));
        off_step_ = static_cast<int>(std::round(step_sec_ * fs));
    }

    if (off_win_ <= 0 || off_step_ <= 0 || off_step_ > off_win_) {
        off_win_  = static_cast<int>(std::round(kDefaultWinLenSec * fs));
        off_step_ = static_cast<int>(std::round(kDefaultStepLenSec * fs));
        win_sec_ = kDefaultWinLenSec;
        step_sec_ = kDefaultStepLenSec;
        LOGGER_WARN("Init: invalid off_win/off_step from config, fallback to default. off_win={}, off_step={}",
                    off_win_, off_step_);
    }

    guard_    = static_cast<int>(std::round(kGuardSec * fs));

    // 流式模式: 初始缓冲为空, 逐窗增长
    N_total_ = 0;
    fecg_full_ = Eigen::VectorXd();
    mecg_full_ = Eigen::VectorXd();
    qrs_global_.clear();
    qrs_maternal_global_.clear();

    prev_step_fecg_ = Eigen::VectorXd();
    prev_step_mecg_ = Eigen::VectorXd();

    win_diag_.clear();
    rejected_fetal_segments_.clear();
    overlap_rescue_history_.clear();
    win_count_ = 0;
    initialized_ = true;

    LOGGER_INFO("========== Init 完成 (流式模式) ==========");
    LOGGER_INFO("窗长: {:.2f} s | 步长: {:.2f} s | fs: {}",
                win_sec_, step_sec_, fs_);
}

// ============================================================
//  ProcessOneWindow — 处理单个窗口 (增量模式, 缓冲动态增长)
// ============================================================

IncrementalWindowResult OfflineSlidingProcessor::ProcessOneWindow(
    const Eigen::MatrixXd& ecg_win)
{
    IncrementalWindowResult inc_result;

    if (!initialized_) {
        LOGGER_ERROR("ProcessOneWindow: 未初始化, 请先调用 Init()");
        return inc_result;
    }

    const int k = win_count_;
    const int focus_win_id = static_cast<int>(k + 1);

    if (ecg_win.rows() != off_win_) {
        LOGGER_ERROR("ProcessOneWindow: ecg_win rows {} != configured off_win {} (win={:.2f}s, step={:.2f}s, fs={})",
                     ecg_win.rows(), off_win_, win_sec_, step_sec_, fs_);
        inc_result.win_index = k;
        return inc_result;
    }

    // 动态计算本窗的全局位置 (等价于原 win_end_list[k])
    // 窗k: win_end_1b = off_win_ + k * off_step_
    int win_end_1b   = off_win_ + k * off_step_;
    int win_start_0b = win_end_1b - off_win_;   // = k * off_step_
    int win_end_0b   = win_end_1b - 1;
    // ============================================================
    // 实验开关：控制拼接使用当前窗倒数第几个 step
    // 0 = 最后一个 step：      [off_win - 1*step, off_win)
    // 1 = 倒数第二个 step：    [off_win - 2*step, off_win - step)
    // 2 = 倒数第三个 step：    [off_win - 3*step, off_win - 2*step)
    // ============================================================
    constexpr int kOutputDelaySteps = 0;  // 今晚测试：先用 1；再改成 2 对照

    // 动态增长缓冲区: 确保 fecg_full_ 至少能容纳 win_end_1b 个采样
    if (fecg_full_.size() < win_end_1b) {
        int old_size = static_cast<int>(fecg_full_.size());
        fecg_full_.conservativeResize(win_end_1b);
        fecg_full_.tail(win_end_1b - old_size).setConstant(
            std::numeric_limits<double>::quiet_NaN());
    }
    if (mecg_full_.size() < win_end_1b) {
        int old_size = static_cast<int>(mecg_full_.size());
        mecg_full_.conservativeResize(win_end_1b);
        mecg_full_.tail(win_end_1b - old_size).setConstant(
            std::numeric_limits<double>::quiet_NaN());
    }
    N_total_ = static_cast<int>(fecg_full_.size());

    // 当前窗 debug 上下文，只用于 FOCUS_WIN 控制保存/打印
WindowDebugContext debug_ctx;
debug_ctx.win_id = focus_win_id;
debug_ctx.start_sample = win_start_0b;
debug_ctx.end_sample = win_end_0b + 1;
debug_ctx.t_start_sec = static_cast<double>(win_start_0b) / static_cast<double>(fs_);
debug_ctx.t_end_sec = static_cast<double>(win_end_0b + 1) / static_cast<double>(fs_);

const bool focus_log_enabled = DebugDumpControl::ShouldDump(focus_win_id);
if (focus_log_enabled) {
    std::cout << "[FOCUS_WIN_STDOUT] win=" << focus_win_id
              << " win_range=[" << debug_ctx.t_start_sec
              << "," << debug_ctx.t_end_sec
              << ") sample=[" << debug_ctx.start_sample
              << "," << debug_ctx.end_sample
              << ")" << std::endl;
}
if (focus_log_enabled) {
    std::ostringstream focus_oss;
    focus_oss << "win=" << focus_win_id << "\n"
              << "win_start_sec=" << debug_ctx.t_start_sec << "\n"
              << "win_end_sec=" << debug_ctx.t_end_sec << "\n"
              << "start_sample=" << debug_ctx.start_sample << "\n"
              << "end_sample=" << debug_ctx.end_sample << "\n";

    std::ostringstream focus_dir;
    focus_dir << DebugDump::Root() << "/focus_windows/win_"
              << std::setw(6) << std::setfill('0') << focus_win_id;

    DebugDump::SaveText(focus_dir.str(), "focus_context", focus_oss.str());
}
// LOGGER_DEBUG("窗 {} | 范围 [{:.2f}, {:.2f}) s | 缓冲长度: {} | focus={}",
//              focus_win_id,
//              debug_ctx.t_start_sec,
//              debug_ctx.t_end_sec,
//              N_total_,
//              focus_log_enabled ? 1 : 0);

    // -------- 1) SingleWindowProcessor --------
    SingleWindowResult sw_result;
    try {
        sw_result = single_proc_.Process(ecg_win, fs_, debug_ctx);
    } catch (const std::exception& ex) {
        LOGGER_ERROR("SingleWindowProcessor failed at win {} [{:.3f},{:.3f}) s: {}",
                    focus_win_id,
                    debug_ctx.t_start_sec,
                    debug_ctx.t_end_sec,
                    ex.what());
        win_diag_.push_back(WinDiag{});
        win_count_++;
        inc_result.win_index = k;
        return inc_result;
    }
        // -------- 2) 输出区间与调试工具 --------
        // int out_local_start  = off_win_ - off_step_;
        // int out_global_start = win_end_1b - off_step_;
        // but 现在改成 kOutputDelaySteps 个 step 后，输出区间更靠近窗末尾，可以多一点时间让算法稳定，也更能反映当前窗的处理效果；但同时也更容易受窗末尾边界效应影响。
        const int out_local_start = off_win_ - (kOutputDelaySteps + 1) * off_step_;
        const int out_local_end = out_local_start + off_step_;
        const int out_global_start = win_start_0b + out_local_start;
        
        if (out_local_start < 0 || out_local_end > off_win_) {
            LOGGER_ERROR(
                "Invalid output segment: delay_steps={} out_local=[{}, {}) off_win={} off_step={}",
                kOutputDelaySteps,
                out_local_start,
                out_local_end,
                off_win_,
                off_step_
            );
        
            inc_result.win_index = k;
            return inc_result;
        }
        
        auto vec_to_string = [](const std::vector<int>& v) {
            std::ostringstream oss;
            oss << "[";
            for (size_t i = 0; i < v.size(); ++i) {
                if (i > 0) oss << ", ";
                oss << v[i];
            }
            oss << "]";
            return oss.str();
        };
    
        auto extract_output_qrs_global = [&](const std::vector<int>& qrs_local) {
            std::vector<int> qrs_global_new;
        
            const int qrs_local_start = out_local_start;
            const int qrs_local_end   = out_local_start + off_step_;
        
            for (int pos : qrs_local) {
                if (pos < 0 || pos >= off_win_) {
                    continue;
                }
        
                // 只提取当前选定的输出 step 段
                if (pos >= qrs_local_start && pos < qrs_local_end) {
                    int global_pos = win_start_0b + pos;
                    qrs_global_new.push_back(global_pos);
                }
            }
        
            std::sort(qrs_global_new.begin(), qrs_global_new.end());
            qrs_global_new.erase(
                std::unique(qrs_global_new.begin(), qrs_global_new.end()),
                qrs_global_new.end()
            );
        
            return qrs_global_new;
        };
    
        auto remove_past_qrs = [](std::vector<int>& qrs_new, int last_global) {
            qrs_new.erase(
                std::remove_if(qrs_new.begin(), qrs_new.end(),
                               [last_global](int v) { return v <= last_global; }),
                qrs_new.end());
        };
    
        if (focus_log_enabled) {
            LOGGER_INFO(
                "[FOCUS_PRE_SELECT] win={} win_range=[{:.3f},{:.3f}) out_range=[{:.3f},{:.3f}) "
                "yt1_shape={}x{} qrscf={} qrsM={} yc_count={} refer_count={} qrscf_count={} "
                "total_time={:.6f}s",
                focus_win_id,
                static_cast<double>(win_start_0b) / fs_,
                static_cast<double>(win_end_0b + 1) / fs_,
                static_cast<double>(out_global_start) / fs_,
                static_cast<double>(out_global_start + off_step_) / fs_,
                sw_result.yt1.rows(),
                sw_result.yt1.cols(),
                sw_result.qrscf.size(),
                sw_result.qrsM.size(),
                sw_result.yc_count,
                sw_result.refer_count,
                sw_result.qrscf_count,
                sw_result.total_time
            );
        }
    
        // -------- 3) 从 yt1 选最佳胎心源 --------
        int best_idx = -1;
        Eigen::VectorXd fecg_win_vec = SelectBestFecg(
            sw_result.yt1, sw_result.qrscf, fs_, off_win_, best_idx);
        const bool fetal_source_valid = (fecg_win_vec.size() > 0);


        double prev_stable_bpm = std::numeric_limits<double>::quiet_NaN();
        // 第一版先用 sw_result.hr_med；后面可以换成全局最近稳定胎心 BPM
        if (std::isfinite(sw_result.hr_med) && sw_result.hr_med > 0.0) {
            prev_stable_bpm = sw_result.hr_med;
        }
        std::vector<SourceDiag> source_diags;
        if (focus_log_enabled) {
            source_diags = BuildSourceDiagLite(
                sw_result.yt1,
                sw_result.qrscf,
                sw_result.qrsM,
                fs_,
                off_win_,
                prev_stable_bpm
            );
        }
    
        if (!fetal_source_valid) {
            LOGGER_WARN("窗 {}: 未选出有效胎心源, 本窗跳过胎儿信号拼接，但继续保留母亲QRS/母亲ECG/QRS诊断", k + 1);
    
            if (focus_log_enabled) {
                LOGGER_WARN(
                    "[FOCUS_SKIP] win={} skipped_after_SelectBestFecg "
                    "yt1_shape={}x{} qrscf={} qrsM={} best_idx={}",
                    focus_win_id,
                    sw_result.yt1.rows(),
                    sw_result.yt1.cols(),
                    sw_result.qrscf.size(),
                    sw_result.qrsM.size(),
                    best_idx
                );
            }
    
            // 明确把胎儿拼接段保留为 NaN，避免误以为已有有效信号
            if (out_global_start >= 0 &&
                out_global_start + off_step_ <= fecg_full_.size()) {
                fecg_full_.segment(out_global_start, off_step_).setConstant(
                    std::numeric_limits<double>::quiet_NaN());
            }
        } else {
            // -------- 4) 胎儿ECG信号拼接 --------
            AlignToPrevWindow(fecg_win_vec, prev_step_fecg_, off_win_, off_step_);
    
            Eigen::VectorXd fecg_step = fecg_win_vec.segment(out_local_start, off_step_);
            fecg_full_.segment(out_global_start, off_step_) = fecg_step;
            prev_step_fecg_ = fecg_step;
        }
    
        // -------- 5) 母亲ECG信号拼接 --------
        // 注意：母亲ECG不应该因为胎心源选择失败而被跳过
        if (sw_result.mecg_src.size() >= off_win_) {
            Eigen::VectorXd mecg_win_vec = sw_result.mecg_src;
            AlignToPrevWindow(mecg_win_vec, prev_step_mecg_, off_win_, off_step_);
    
            Eigen::VectorXd mecg_step = mecg_win_vec.segment(out_local_start, off_step_);
            mecg_full_.segment(out_global_start, off_step_) = mecg_step;
            prev_step_mecg_ = mecg_step;
        }
    
       // -------- 6) 胎儿QRS候选提取：先只提取，不立即插入全局 --------
std::vector<int> new_qrs;
if (!sw_result.qrscf.empty()) {
    
    new_qrs = extract_output_qrs_global(sw_result.qrscf);

    if (!qrs_global_.empty()) {
        remove_past_qrs(new_qrs, qrs_global_.back());
    }
}

// 保存 gate 前原始胎儿 QRS，后续 raw 诊断必须用它
std::vector<int> new_qrs_raw = new_qrs;
const int new_qrs_raw_count = static_cast<int>(new_qrs_raw.size());

// -------- 7) 母亲QRS拼接：母亲QRS仍然正常保存 --------
std::vector<int> new_qrs_m;
if (!sw_result.qrsM.empty()) {
    
    new_qrs_m = extract_output_qrs_global(sw_result.qrsM);

    if (!qrs_maternal_global_.empty()) {
        remove_past_qrs(new_qrs_m, qrs_maternal_global_.back());
    }

    qrs_maternal_global_.insert(qrs_maternal_global_.end(),
                                 new_qrs_m.begin(), new_qrs_m.end());
}

// -------- 7b) Overlap Rescue：用当前窗倒数第二段救回上一窗 rejected 输出段 --------
// TryOverlapRescueFromCurrentWindow(
//     focus_win_id,
//     win_start_0b,
//     sw_result.qrscf
// );

// -------- 8) 胎儿新增段有效性诊断 --------
auto build_new_segment_diag = [&](const std::vector<int>& qf,
                                  const std::vector<int>& qm) {
    SourceDiag d;
    d.src_idx = best_idx;

    FillQrsRhythmDiag(d, qf, fs_);
    FillMaternalOverlapDiag(d, qf, qm, fs_, 0.06);

    d.suspect =
        (!d.bpm_in_fetal_range) ||
        d.maternal_like ||
        (std::isfinite(d.rr_med_sec) && d.rr_med_sec > 0.60);

    return d;
};

// 注意：raw 诊断必须基于 new_qrs_raw，而不是后面可能被 clear 的 new_qrs
SourceDiag raw_seg_diag = build_new_segment_diag(new_qrs_raw, new_qrs_m);

// -------- 9) 胎儿QRS local gate --------
bool reject_fetal_qrs = false;

if (!new_qrs_raw.empty()) {
    reject_fetal_qrs =
        raw_seg_diag.suspect &&
        (
            raw_seg_diag.maternal_like ||
            (std::isfinite(raw_seg_diag.bpm) && raw_seg_diag.bpm < 100.0) ||
            (std::isfinite(raw_seg_diag.rr_med_sec) && raw_seg_diag.rr_med_sec > 0.60)
        );
}

if (reject_fetal_qrs) {
    LOGGER_WARN(
        "[FETAL_LOCAL_GATE] reject win={} out_range=[{:.3f},{:.3f}) "
        "raw_f_count={} accepted_f_count={} new_m_count={} "
        "raw_bpm={:.3f} raw_rr_med_sample={:.3f} raw_rr_med_sec={:.4f} "
        "raw_rr_cv={:.4f} raw_nearM={} raw_overlap={:.3f} raw_maternal_like={}",
        focus_win_id,
        static_cast<double>(out_global_start) / fs_,
        static_cast<double>(out_global_start + off_step_) / fs_,
        new_qrs_raw_count,
        0,
        static_cast<int>(new_qrs_m.size()),
        raw_seg_diag.bpm,
        raw_seg_diag.rr_med_sample,
        raw_seg_diag.rr_med_sec,
        raw_seg_diag.rr_cv,
        raw_seg_diag.near_maternal_count,
        raw_seg_diag.maternal_overlap_ratio,
        raw_seg_diag.maternal_like ? 1 : 0
    );
    RejectedFetalSegment seg;
    seg.win_id = focus_win_id;
    seg.start_sample = out_global_start;
    seg.end_sample = out_global_start + off_step_;
    seg.raw_count = new_qrs_raw_count;
    seg.raw_bpm = raw_seg_diag.bpm;
    seg.raw_rr_med_sec = raw_seg_diag.rr_med_sec;
    seg.raw_overlap = raw_seg_diag.maternal_overlap_ratio;
    seg.maternal_like = raw_seg_diag.maternal_like;

    rejected_fetal_segments_.push_back(seg);

    new_qrs.clear();
} else {
    qrs_global_.insert(qrs_global_.end(), new_qrs.begin(), new_qrs.end());
}

// -------- Focus window QRS debug: Release模式轻量日志 --------
if (focus_log_enabled) {
    LOGGER_INFO(
        "[FOCUS_WIN] win={}  output_delay_steps={} fetal_source_valid={} best_idx={} "
        "win_range=[{:.3f},{:.3f}) out_range=[{:.3f},{:.3f}) "
        "out_local_start={} off_win={} off_step={} guard={} "
        "sw_qrscf={} sw_qrsM={} raw_fetal={} accepted_fetal={} new_maternal={} "
        "global_fetal={} global_maternal={}",
        focus_win_id,
        kOutputDelaySteps,
        fetal_source_valid ? 1 : 0,
        best_idx,
        static_cast<double>(win_start_0b) / fs_,
        static_cast<double>(win_end_0b + 1) / fs_,
        static_cast<double>(out_global_start) / fs_,
        static_cast<double>(out_global_start + off_step_) / fs_,
        out_local_start,
        off_win_,
        off_step_,
        guard_,
        sw_result.qrscf.size(),
        sw_result.qrsM.size(),
        new_qrs_raw_count,
        static_cast<int>(new_qrs.size()),
        static_cast<int>(new_qrs_m.size()),
        qrs_global_.size(),
        qrs_maternal_global_.size()
    );

    LOGGER_INFO("[FOCUS_WIN] win={} sw_qrscf_local={}",
                focus_win_id, vec_to_string(sw_result.qrscf));

    LOGGER_INFO("[FOCUS_WIN] win={} new_qrs_f_raw_global={}",
                focus_win_id, vec_to_string(new_qrs_raw));

    LOGGER_INFO("[FOCUS_WIN] win={} new_qrs_f_accepted_global={}",
                focus_win_id, vec_to_string(new_qrs));

    LOGGER_INFO("[FOCUS_WIN] win={} sw_qrsM_local={}",
                focus_win_id, vec_to_string(sw_result.qrsM));

    LOGGER_INFO("[FOCUS_WIN] win={} new_qrs_m_global={}",
                focus_win_id, vec_to_string(new_qrs_m));

    LOGGER_INFO(
        "[FOCUS_NEW_SEG] win={} out_range=[{:.3f},{:.3f}) "
        "raw_f_count={} accepted_f_count={} new_m_count={} "
        "raw_fetal_bpm={:.3f} raw_rr_med_sample={:.3f} raw_rr_med_sec={:.4f} "
        "raw_rr_cv={:.4f} raw_nearM={} raw_overlap={:.3f} "
        "raw_maternal_like={} rejected={}",
        focus_win_id,
        static_cast<double>(out_global_start) / fs_,
        static_cast<double>(out_global_start + off_step_) / fs_,
        new_qrs_raw_count,
        static_cast<int>(new_qrs.size()),
        static_cast<int>(new_qrs_m.size()),
        raw_seg_diag.bpm,
        raw_seg_diag.rr_med_sample,
        raw_seg_diag.rr_med_sec,
        raw_seg_diag.rr_cv,
        raw_seg_diag.near_maternal_count,
        raw_seg_diag.maternal_overlap_ratio,
        raw_seg_diag.maternal_like ? 1 : 0,
        reject_fetal_qrs ? 1 : 0
    );

    LOGGER_INFO("[FOCUS_SRC_SUMMARY] win={} best_idx={} source_diag_count={}",
                focus_win_id, best_idx, source_diags.size());

    const int max_print = static_cast<int>(std::min<size_t>(source_diags.size(), 12));
    for (int ii = 0; ii < max_print; ++ii) {
        const auto& d = source_diags[ii];

        LOGGER_INFO(
            "[FOCUS_SRC] win={} rank={} src={} selected_best={} "
            "score={:.6f} qrs_count={} bpm={:.3f} rr_med_sample={:.3f} "
            "rr_med_sec={:.4f} rr_cv={:.4f} nearM={} overlap={:.3f} "
            "bpm_fetal={} maternal_like={} prev_dev={:.3f} suspect={}",
            focus_win_id,
            ii + 1,
            d.src_idx,
            (d.src_idx == best_idx ? 1 : 0),
            d.select_score,
            d.qrs_count,
            d.bpm,
            d.rr_med_sample,
            d.rr_med_sec,
            d.rr_cv,
            d.near_maternal_count,
            d.maternal_overlap_ratio,
            d.bpm_in_fetal_range ? 1 : 0,
            d.maternal_like ? 1 : 0,
            d.prev_bpm_dev,
            d.suspect ? 1 : 0
        );
    }
}

    // -------- 窗级诊断记录 --------
    WinDiag wd;
    wd.win_start_sec    = static_cast<double>(win_start_0b) / fs_;
    wd.win_end_sec      = static_cast<double>(win_end_0b + 1) / fs_;
    wd.out_start_sec    = static_cast<double>(out_global_start) / fs_;
    wd.out_end_sec      = static_cast<double>(out_global_start + off_step_) / fs_;
    wd.best_idx         = best_idx;
    wd.new_qrs_count    = static_cast<int>(new_qrs.size());
    wd.yc_count         = sw_result.yc_count;
    wd.refer_count      = sw_result.refer_count;
    wd.qrscf_count      = sw_result.qrscf_count;
    wd.hr_med           = sw_result.hr_med;
    win_diag_.push_back(wd);

    LOGGER_DEBUG("窗 {} 完成 | best_idx={} | new_qrs={}",
                 k + 1, best_idx, new_qrs.size());

    // 填充增量结果
    inc_result.diag = wd;
    inc_result.new_qrs_fetal = new_qrs;
    inc_result.new_qrs_maternal = new_qrs_m;
    inc_result.win_index = k;
    inc_result.valid = fetal_source_valid;

    win_count_++;
    return inc_result;
}

// ============================================================
//  RunPostProcessing — Part B 全局后处理 (const, 不修改内部状态)
// ============================================================

OfflineSlidingResult OfflineSlidingProcessor::RunPostProcessing() const
{
    OfflineSlidingResult result;

    // 拷贝累积数据
    result.fecg_full = fecg_full_;
    result.mecg_full = mecg_full_;
    result.qrs_global = qrs_global_;
    result.qrs_maternal_global = qrs_maternal_global_;
    result.win_diag = win_diag_;

    LOGGER_INFO("Pending rejected fetal segments count: {}", rejected_fetal_segments_.size());
    LOGGER_INFO("Overlap rescue history count: {}", overlap_rescue_history_.size());    
    for (const auto& rec : overlap_rescue_history_) {
        LOGGER_INFO(
            "[OVERLAP_RESCUE_HISTORY] target_win={} range=[{:.3f},{:.3f}) "
            "reason={} old_count={} rescue_count={} final_count={} "
            "rescue_bpm={:.3f} rr_cv={:.4f} maternal_overlap={:.3f} status={}",
            rec.bin_index,
            rec.t_start_sec,
            rec.t_end_sec,
            rec.reason,
            static_cast<int>(rec.old_qrs.size()),
            static_cast<int>(rec.rescue_qrs.size()),
            static_cast<int>(rec.final_qrs.size()),
            rec.rescue_bpm,
            rec.rr_cv,
            rec.maternal_overlap,
            QrsOverlapRescue::StatusToString(rec.status)
        );
    }

    for (const auto& seg : rejected_fetal_segments_) {
        LOGGER_INFO(
            "[REJECTED_SEG] win={} range=[{:.3f},{:.3f}) raw_count={} "
            "raw_bpm={:.3f} raw_rr_med_sec={:.4f} raw_overlap={:.3f} maternal_like={}",
            seg.win_id,
            static_cast<double>(seg.start_sample) / fs_,
            static_cast<double>(seg.end_sample) / fs_,
            seg.raw_count,
            seg.raw_bpm,
            seg.raw_rr_med_sec,
            seg.raw_overlap,
            seg.maternal_like ? 1 : 0
        );
    }

    // B1: 去除过近 QRS (胎儿)
    result.qrs_global = RemoveTooCloseQrs(result.qrs_global, fs_, 0.2);

    // B1b: 去除过近 QRS (母亲)
    result.qrs_maternal_global = RemoveTooCloseQrs(result.qrs_maternal_global, fs_, 0.4);

    // B2: RR 成对异常修正 (胎儿)
    result.qrs_global_rrfix = QrsRrPairRefiner::Refine(
        result.qrs_global, result.fecg_full, fs_);

    LOGGER_INFO("RR成对修正: input={} -> output={}",
                result.qrs_global.size(), result.qrs_global_rrfix.size());

    // B3: FHR 栅格生成
    FhrGridBuilder grid_builder;
    FhrGridResult grid_result = grid_builder.Build(
        result.qrs_global_rrfix, N_total_, static_cast<double>(fs_), GetFhrGridConfig());

    result.t_grid   = grid_result.t_grid;
    result.fhr_grid = grid_result.fhr_grid;

    // B4: bin 连续性
    FhrBinContinuity bin_cont;
    double total_sec = static_cast<double>(N_total_ - 1) / fs_;
    FhrBinResult bin_result = bin_cont.Apply(
        result.t_grid, result.fhr_grid, grid_result.dbg, total_sec, GetBinConfig());

    result.fhr_grid_cont = bin_result.fhr_out;
    result.bin_info      = bin_result.bin_info;
    // -------- Debug: pending rejected segment -> bin index --------
{
    const FhrBinConfig bin_cfg = GetBinConfig();
    const double bin_sec = bin_cfg.bin_sec;

    LOGGER_INFO(
        "[PENDING_REJECT_TO_BIN_BEGIN] pending_count={} bin_sec={:.3f} bin_info_count={}",
        static_cast<int>(rejected_fetal_segments_.size()),
        bin_sec,
        static_cast<int>(result.bin_info.size())
    );

    for (const auto& seg : rejected_fetal_segments_) {
        const double s_sec = static_cast<double>(seg.start_sample) / static_cast<double>(fs_);
        const double e_sec = static_cast<double>(seg.end_sample) / static_cast<double>(fs_);

        int b0 = static_cast<int>(std::floor(s_sec / bin_sec));
        int b1 = static_cast<int>(std::floor((e_sec - 1.0 / fs_) / bin_sec));

        b0 = std::max(0, b0);
        b1 = std::min(static_cast<int>(result.bin_info.size()) - 1, b1);

        LOGGER_INFO(
            "[PENDING_REJECT_TO_BIN] win={} seg=[{:.3f},{:.3f}) sample=[{}, {}) "
            "bin_range=[{}, {}]",
            seg.win_id,
            s_sec,
            e_sec,
            seg.start_sample,
            seg.end_sample,
            b0,
            b1
        );
    }
}

    // B5: 坏段溯源
    BadRunAnalyzer run_analyzer;
    result.run_detail = run_analyzer.Analyze(
        result.bin_info, grid_result.dbg, result.win_diag);

    LOGGER_INFO("BadRun分析完成, 坏run数: {}", result.run_detail.size());

    // B6: 桥接修复
    // -------- Force pending rejected segments to NaN before bridge --------
{
    for (const auto& seg : rejected_fetal_segments_) {
        const double s_sec = static_cast<double>(seg.start_sample) / static_cast<double>(fs_);
        const double e_sec = static_cast<double>(seg.end_sample) / static_cast<double>(fs_);

        int forced_count = 0;

        for (int i = 0; i < result.t_grid.size(); ++i) {
            const double t = result.t_grid(i);

            if (t >= s_sec && t < e_sec) {
                result.fhr_grid_cont(i) = std::numeric_limits<double>::quiet_NaN();
                forced_count++;
            }
        }

        LOGGER_INFO(
            "[PENDING_REJECT_FORCE_NAN] win={} range=[{:.3f},{:.3f}) forced_grid_count={}",
            seg.win_id,
            s_sec,
            e_sec,
            forced_count
        );
    }
}
    FhrBadBinRepairer bridge_repairer;
    FhrRepairResult repair_result = bridge_repairer.Repair(
        result.t_grid, result.fhr_grid_cont, result.bin_info, GetBridgeConfig());

    result.bridge_mask = repair_result.bridge_mask;

//     // -------- Debug: check bridge mask for pending rejected segment --------
// {
//     const FhrBinConfig bin_cfg = GetBinConfig();
//     const double bin_sec = bin_cfg.bin_sec;

//     for (const auto& seg : rejected_fetal_segments_) {
//         const double s_sec = static_cast<double>(seg.start_sample) / static_cast<double>(fs_);
//         const double e_sec = static_cast<double>(seg.end_sample) / static_cast<double>(fs_);

//         int b0 = static_cast<int>(std::floor(s_sec / bin_sec));
//         int b1 = static_cast<int>(std::floor((e_sec - 1.0 / fs_) / bin_sec));

//         b0 = std::max(0, b0);
//         b1 = std::min(static_cast<int>(result.bridge_mask.size()) - 1, b1);

//         for (int b = b0; b <= b1; ++b) {
//             LOGGER_INFO(
//                 "[PENDING_REJECT_BRIDGE_CHECK] win={} seg=[{:.3f},{:.3f}) "
//                 "bin={} bridge_mask={}",
//                 seg.win_id,
//                 s_sec,
//                 e_sec,
//                 b,
//                 result.bridge_mask[b] ? 1 : 0
//             );
//         }
//     }
// }

Eigen::VectorXd fhr_after_bridge = repair_result.fhr_grid;
result.bridge_mask = repair_result.bridge_mask;

// 对 overlap rescue 失败仍 pending 的段，做最后强制 bridge override
ForceBridgePendingRejectedSegments(
    rejected_fetal_segments_,
    result.t_grid,
    fhr_after_bridge,
    result.bridge_mask,
    fs_
);

    // B7: 散乱段修复
    FhrScatterRepairer scatter_repairer;
    FhrScatterResult scatter_result = scatter_repairer.Repair(
        result.t_grid, fhr_after_bridge, grid_result.dbg,
        result.run_detail, GetScatterConfig());

    result.fhr_grid_final = scatter_result.fhr_grid;
    result.scatter_mask   = scatter_result.scatter_mask;

    // 标记为中间结果
    result.n_provisional_bins = 2;

    return result;
}

// ============================================================
//  Finalize — 最终输出 + 重置状态
// ============================================================

OfflineSlidingResult OfflineSlidingProcessor::Finalize()
{
    LOGGER_INFO("滑窗循环完成, 清理前全局胎儿 QRS 数: {}, 清理前全局母亲 QRS 数: {}",
            qrs_global_.size(), qrs_maternal_global_.size());

    OfflineSlidingResult result = RunPostProcessing();
    result.n_provisional_bins = 0;

    // 重置状态, 允许复用
    initialized_ = false;

    LOGGER_INFO("========== 离线滑窗处理完成 (Finalize) ==========");
    LOGGER_INFO("Finalize完成, 清理后全局胎儿 QRS 数: {}, 清理后全局母亲 QRS 数: {}",
        result.qrs_global.size(), result.qrs_maternal_global.size());
    return result;
}

// ============================================================
//  Process — 主入口 (批处理封装, 向后兼容)
// ============================================================

OfflineSlidingResult OfflineSlidingProcessor::Process(
    const Eigen::MatrixXd& ecg, int fs)
{
    auto t_all_start = std::chrono::steady_clock::now();

    const int N = static_cast<int>(ecg.rows());

    // 批处理模式: Init 后预分配缓冲 (避免反复 conservativeResize)
    Init(fs);
    fecg_full_ = Eigen::VectorXd::Constant(N, std::numeric_limits<double>::quiet_NaN());
    mecg_full_ = Eigen::VectorXd::Constant(N, std::numeric_limits<double>::quiet_NaN());
    N_total_ = N;

    // 预计算窗口数: off_win, off_win+off_step, ..., <= N
    const int n_win = (N >= off_win_) ? ((N - off_win_) / off_step_ + 1) : 0;

    LOGGER_INFO("========== 开始离线滑窗处理 (批处理) ==========");
    LOGGER_INFO("总数据时长: {:.2f} s | 窗数: {}", static_cast<double>(N) / fs, n_win);

    for (int k = 0; k < n_win; ++k) {
        int win_start = k * off_step_;
        Eigen::MatrixXd ecg_win = ecg.middleRows(win_start, off_win_);
        ProcessOneWindow(ecg_win);

        // 每5个窗汇报一次
        if ((k + 1) % 5 == 0 || k == n_win - 1) {
            auto elapsed = std::chrono::steady_clock::now() - t_all_start;
            double elapsed_sec = std::chrono::duration<double>(elapsed).count();
            LOGGER_INFO("累计进度: {}/{} 窗 | 已运行 {:.2f} s", k + 1, n_win, elapsed_sec);
        }
    }

    OfflineSlidingResult result = Finalize();

    auto elapsed = std::chrono::steady_clock::now() - t_all_start;
    double total_time = std::chrono::duration<double>(elapsed).count();
    LOGGER_INFO("========== 离线滑窗处理完成 | 总耗时: {:.2f} s ==========", total_time);

    return result;
}

} // namespace OfflineSliding
DEFAULT_NAMESPACE_END

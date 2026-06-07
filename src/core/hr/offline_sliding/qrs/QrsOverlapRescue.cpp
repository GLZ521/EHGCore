#include "core/hr/offline_sliding/qrs/QrsOverlapRescue.h"
#include "core/common/constant.h"
#include "core/common/logger.h"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <numeric>
#include <string>
#include <sstream>

DEFAULT_NAMESPACE_BEGIN
namespace OfflineSliding {

QrsOverlapRescueResult QrsOverlapRescue::Rescue(
    const std::vector<QrsRejectedSegment>& rejected_segments,
    const std::vector<int>& current_qrs_global,
    const std::vector<int>& next_qrs_global,
    const std::vector<int>& maternal_qrs_global,
    int fs,
    const QrsOverlapRescueConfig& cfg)
{
    QrsOverlapRescueResult result;
    result.qrs_after_rescue = SortUnique(current_qrs_global);

    if (fs <= 0) {
        result.segments_need_bridge = rejected_segments;
        result.rescue_failed_count = static_cast<int>(rejected_segments.size());
        return result;
    }

    if (rejected_segments.empty()) {
        return result;
    }

    for (const auto& seg : rejected_segments) {
        QrsRescuedSegment rec;
        rec.bin_index = seg.bin_index;
        rec.t_start_sec = seg.t_start_sec;
        rec.t_end_sec = seg.t_end_sec;
        rec.reason = seg.reason;

        if (seg.t_end_sec <= seg.t_start_sec) {
            rec.status = QrsRescueStatus::FailedNoCandidate;
            result.segments.push_back(rec);
            result.segments_need_bridge.push_back(seg);
            result.rescue_failed_count++;
            continue;
        }

        rec.old_qrs = ExtractQrsInRange(
            result.qrs_after_rescue,
            seg.t_start_sec,
            seg.t_end_sec,
            fs
        );

        rec.old_bpm = ComputeBpmByCount(
            rec.old_qrs,
            seg.t_start_sec,
            seg.t_end_sec
        );

        /**
         * 核心：
         * 下一窗的真实检测结果本身已经是全局 sample index。
         * 所以这里不需要关心“下一窗倒数第二段”的局部下标，
         * 只需要用当前 reject 段的全局时间范围直接截取 next_qrs_global。
         *
         * 当前窗最后 5s [25,30)
         * 下一窗倒数第二 5s 也是全局 [25,30)
         */
        rec.rescue_qrs = ExtractQrsInRange(
            next_qrs_global,
            seg.t_start_sec,
            seg.t_end_sec,
            fs
        );

        rec.context_bpm = ComputeContextBpm(
            result.qrs_after_rescue,
            seg.t_start_sec,
            seg.t_end_sec,
            fs
        );

        double rescue_bpm = std::numeric_limits<double>::quiet_NaN();
        double rr_cv = std::numeric_limits<double>::quiet_NaN();
        double maternal_overlap = std::numeric_limits<double>::quiet_NaN();

        rec.status = ValidateRescueQrs(
            rec.rescue_qrs,
            maternal_qrs_global,
            seg.t_start_sec,
            seg.t_end_sec,
            rec.context_bpm,
            fs,
            cfg,
            rescue_bpm,
            rr_cv,
            maternal_overlap
        );

        rec.rescue_bpm = rescue_bpm;
        rec.rr_cv = rr_cv;
        rec.maternal_overlap = maternal_overlap;

        if (rec.status == QrsRescueStatus::RescuedByNextWindow) {
            result.qrs_after_rescue = ReplaceQrsInRange(
                result.qrs_after_rescue,
                rec.rescue_qrs,
                seg.t_start_sec,
                seg.t_end_sec,
                fs
            );

            const int min_dist_samples =
                std::max(1, static_cast<int>(std::round(cfg.fetal_min_dist_sec * fs)));

            result.qrs_after_rescue = RemoveTooCloseQrs(
                SortUnique(result.qrs_after_rescue),
                min_dist_samples
            );

            rec.final_qrs = ExtractQrsInRange(
                result.qrs_after_rescue,
                seg.t_start_sec,
                seg.t_end_sec,
                fs
            );

            result.rescue_success_count++;
        } else {
            rec.final_qrs = rec.old_qrs;
            result.segments_need_bridge.push_back(seg);
            result.rescue_failed_count++;
        }

        LOGGER_INFO(
            "[QRS_OVERLAP_RESCUE] bin={} range=[{:.3f},{:.3f}) reason={} "
            "old_count={} rescue_count={} old_bpm={:.3f} rescue_bpm={:.3f} "
            "context_bpm={:.3f} rr_cv={:.4f} maternal_overlap={:.3f} status={}",
            rec.bin_index,
            rec.t_start_sec,
            rec.t_end_sec,
            rec.reason,
            static_cast<int>(rec.old_qrs.size()),
            static_cast<int>(rec.rescue_qrs.size()),
            rec.old_bpm,
            rec.rescue_bpm,
            rec.context_bpm,
            rec.rr_cv,
            rec.maternal_overlap,
            StatusToString(rec.status)
        );

        result.segments.push_back(rec);
    }

    result.qrs_after_rescue = SortUnique(result.qrs_after_rescue);
    return result;
}

std::vector<int> QrsOverlapRescue::ExtractQrsInRange(
    const std::vector<int>& qrs,
    double t_start_sec,
    double t_end_sec,
    int fs)
{
    std::vector<int> out;

    if (fs <= 0 || t_end_sec <= t_start_sec) {
        return out;
    }

    const int s0 = static_cast<int>(std::round(t_start_sec * fs));
    const int s1 = static_cast<int>(std::round(t_end_sec * fs));

    for (int q : qrs) {
        if (q >= s0 && q < s1) {
            out.push_back(q);
        }
    }

    return SortUnique(out);
}

std::vector<int> QrsOverlapRescue::ReplaceQrsInRange(
    const std::vector<int>& qrs_global,
    const std::vector<int>& replacement_qrs,
    double t_start_sec,
    double t_end_sec,
    int fs)
{
    std::vector<int> out;

    if (fs <= 0 || t_end_sec <= t_start_sec) {
        return qrs_global;
    }

    const int s0 = static_cast<int>(std::round(t_start_sec * fs));
    const int s1 = static_cast<int>(std::round(t_end_sec * fs));

    out.reserve(qrs_global.size() + replacement_qrs.size());

    for (int q : qrs_global) {
        if (q < s0 || q >= s1) {
            out.push_back(q);
        }
    }

    for (int q : replacement_qrs) {
        if (q >= s0 && q < s1) {
            out.push_back(q);
        }
    }

    return SortUnique(out);
}

std::vector<int> QrsOverlapRescue::SortUnique(
    const std::vector<int>& qrs)
{
    std::vector<int> out = qrs;
    std::sort(out.begin(), out.end());
    out.erase(std::unique(out.begin(), out.end()), out.end());
    return out;
}

std::vector<int> QrsOverlapRescue::RemoveTooCloseQrs(
    const std::vector<int>& qrs,
    int min_dist_samples)
{
    std::vector<int> sorted = SortUnique(qrs);

    if (sorted.empty()) {
        return sorted;
    }

    if (min_dist_samples <= 0) {
        return sorted;
    }

    std::vector<int> out;
    out.reserve(sorted.size());
    out.push_back(sorted.front());

    for (size_t i = 1; i < sorted.size(); ++i) {
        if (sorted[i] - out.back() >= min_dist_samples) {
            out.push_back(sorted[i]);
        }
    }

    return out;
}

double QrsOverlapRescue::ComputeBpm(
    const std::vector<int>& qrs,
    int fs)
{
    if (fs <= 0 || qrs.size() < 2) {
        return std::numeric_limits<double>::quiet_NaN();
    }

    std::vector<int> sorted = SortUnique(qrs);
    if (sorted.size() < 2) {
        return std::numeric_limits<double>::quiet_NaN();
    }

    std::vector<double> rr;
    rr.reserve(sorted.size() - 1);

    for (size_t i = 1; i < sorted.size(); ++i) {
        const double d = static_cast<double>(sorted[i] - sorted[i - 1]) / fs;
        if (d > 0.0) {
            rr.push_back(d);
        }
    }

    if (rr.empty()) {
        return std::numeric_limits<double>::quiet_NaN();
    }

    std::sort(rr.begin(), rr.end());

    double med_rr = 0.0;
    const size_t n = rr.size();

    if (n % 2 == 1) {
        med_rr = rr[n / 2];
    } else {
        med_rr = 0.5 * (rr[n / 2 - 1] + rr[n / 2]);
    }

    if (med_rr <= 0.0) {
        return std::numeric_limits<double>::quiet_NaN();
    }

    return 60.0 / med_rr;
}

double QrsOverlapRescue::ComputeBpmByCount(
    const std::vector<int>& qrs,
    double t_start_sec,
    double t_end_sec)
{
    const double dur = t_end_sec - t_start_sec;
    if (dur <= 0.0 || qrs.empty()) {
        return std::numeric_limits<double>::quiet_NaN();
    }

    return 60.0 * static_cast<double>(qrs.size()) / dur;
}

double QrsOverlapRescue::ComputeRrCv(
    const std::vector<int>& qrs,
    int fs)
{
    if (fs <= 0 || qrs.size() < 3) {
        return std::numeric_limits<double>::quiet_NaN();
    }

    std::vector<int> sorted = SortUnique(qrs);
    if (sorted.size() < 3) {
        return std::numeric_limits<double>::quiet_NaN();
    }

    std::vector<double> rr;
    rr.reserve(sorted.size() - 1);

    for (size_t i = 1; i < sorted.size(); ++i) {
        const double d = static_cast<double>(sorted[i] - sorted[i - 1]) / fs;
        if (d > 0.0) {
            rr.push_back(d);
        }
    }

    if (rr.size() < 2) {
        return std::numeric_limits<double>::quiet_NaN();
    }

    const double mean =
        std::accumulate(rr.begin(), rr.end(), 0.0) / static_cast<double>(rr.size());

    if (mean <= 0.0) {
        return std::numeric_limits<double>::quiet_NaN();
    }

    double var = 0.0;
    for (double x : rr) {
        const double d = x - mean;
        var += d * d;
    }

    var /= static_cast<double>(rr.size());
    const double sd = std::sqrt(var);

    return sd / mean;
}

double QrsOverlapRescue::ComputeMaternalOverlapRatio(
    const std::vector<int>& fetal_qrs,
    const std::vector<int>& maternal_qrs,
    double tol_sec,
    int fs)
{
    if (fs <= 0 || fetal_qrs.empty() || maternal_qrs.empty()) {
        return 0.0;
    }

    const int tol = std::max(1, static_cast<int>(std::round(tol_sec * fs)));

    std::vector<int> f = SortUnique(fetal_qrs);
    std::vector<int> m = SortUnique(maternal_qrs);

    int overlap = 0;
    size_t j = 0;

    for (int fq : f) {
        while (j < m.size() && m[j] < fq - tol) {
            ++j;
        }

        bool hit = false;

        if (j < m.size() && std::abs(m[j] - fq) <= tol) {
            hit = true;
        }

        if (j > 0 && std::abs(m[j - 1] - fq) <= tol) {
            hit = true;
        }

        if (hit) {
            overlap++;
        }
    }

    return static_cast<double>(overlap) / static_cast<double>(f.size());
}

static std::string BuildMaternalOverlapDebugString(
    const std::vector<int>& fetal_qrs,
    const std::vector<int>& maternal_qrs,
    double tol_sec,
    int fs)
{
    std::ostringstream oss;

    if (fs <= 0) {
        return "invalid_fs";
    }

    const int tol = std::max(1, static_cast<int>(std::round(tol_sec * fs)));

    std::vector<int> f = fetal_qrs;
    std::vector<int> m = maternal_qrs;

    std::sort(f.begin(), f.end());
    f.erase(std::unique(f.begin(), f.end()), f.end());

    std::sort(m.begin(), m.end());
    m.erase(std::unique(m.begin(), m.end()), m.end());

    oss << "tol=" << tol << " samples, pairs=[";

    for (size_t i = 0; i < f.size(); ++i) {
        int fq = f[i];

        auto it = std::lower_bound(m.begin(), m.end(), fq);

        int best_m = -1;
        int best_dist = std::numeric_limits<int>::max();

        if (it != m.end()) {
            int d = std::abs(*it - fq);
            if (d < best_dist) {
                best_dist = d;
                best_m = *it;
            }
        }

        if (it != m.begin()) {
            auto it_prev = std::prev(it);
            int d = std::abs(*it_prev - fq);
            if (d < best_dist) {
                best_dist = d;
                best_m = *it_prev;
            }
        }

        if (i > 0) oss << "; ";

        oss << "f=" << fq;

        if (best_m >= 0) {
            oss << ",m=" << best_m
                << ",d=" << best_dist
                << ",hit=" << (best_dist <= tol ? 1 : 0);
        } else {
            oss << ",m=NA,d=NA,hit=0";
        }
    }

    oss << "]";

    return oss.str();
}


double QrsOverlapRescue::ComputeContextBpm(
    const std::vector<int>& qrs_global,
    double t_start_sec,
    double t_end_sec,
    int fs)
{
    if (fs <= 0 || t_end_sec <= t_start_sec) {
        return std::numeric_limits<double>::quiet_NaN();
    }

    /**
     * 上下文定义：
     * 取被 rescue 段前后各 10s，但排除 rescue 段本身。
     *
     * 这样可以避免 reject 段中的错误 QRS 影响 context_bpm。
     */
    const double ctx_sec = 10.0;

    const double left_start = std::max(0.0, t_start_sec - ctx_sec);
    const double left_end = t_start_sec;

    const double right_start = t_end_sec;
    const double right_end = t_end_sec + ctx_sec;

    std::vector<int> ctx;

    auto left = ExtractQrsInRange(qrs_global, left_start, left_end, fs);
    auto right = ExtractQrsInRange(qrs_global, right_start, right_end, fs);

    ctx.insert(ctx.end(), left.begin(), left.end());
    ctx.insert(ctx.end(), right.begin(), right.end());

    ctx = SortUnique(ctx);

    double bpm = ComputeBpm(ctx, fs);

    if (IsFinite(bpm)) {
        return bpm;
    }

    /**
     * 如果左右上下文太少，退化为 count-based。
     */
    const double dur = (left_end - left_start) + (right_end - right_start);
    if (dur > 0.0 && !ctx.empty()) {
        return 60.0 * static_cast<double>(ctx.size()) / dur;
    }

    return std::numeric_limits<double>::quiet_NaN();
}

QrsRescueStatus QrsOverlapRescue::ValidateRescueQrs(
    const std::vector<int>& rescue_qrs_raw,
    const std::vector<int>& maternal_qrs_global,
    double t_start_sec,
    double t_end_sec,
    double context_bpm,
    int fs,
    const QrsOverlapRescueConfig& cfg,
    double& out_rescue_bpm,
    double& out_rr_cv,
    double& out_maternal_overlap)
{
    out_rescue_bpm = std::numeric_limits<double>::quiet_NaN();
    out_rr_cv = std::numeric_limits<double>::quiet_NaN();
    out_maternal_overlap = std::numeric_limits<double>::quiet_NaN();

    if (fs <= 0 || t_end_sec <= t_start_sec) {
        LOGGER_WARN(
            "[QRS_RESCUE_VALIDATE_FAIL] reason=invalid_range range=[{:.3f},{:.3f}) fs={}",
            t_start_sec,
            t_end_sec,
            fs
        );
        return QrsRescueStatus::FailedNoCandidate;
    }

    std::vector<int> rescue_qrs = SortUnique(rescue_qrs_raw);

    if (rescue_qrs.empty()) {
        LOGGER_WARN(
            "[QRS_RESCUE_VALIDATE_FAIL] reason=empty_candidate range=[{:.3f},{:.3f})",
            t_start_sec,
            t_end_sec
        );
        return QrsRescueStatus::FailedNoCandidate;
    }

    if (static_cast<int>(rescue_qrs.size()) < cfg.min_qrs_in_bin) {
        out_rescue_bpm = ComputeBpmByCount(rescue_qrs, t_start_sec, t_end_sec);

        LOGGER_WARN(
            "[QRS_RESCUE_VALIDATE_FAIL] reason=too_few_qrs "
            "range=[{:.3f},{:.3f}) count={} min_count={} bpm={:.3f}",
            t_start_sec,
            t_end_sec,
            static_cast<int>(rescue_qrs.size()),
            cfg.min_qrs_in_bin,
            out_rescue_bpm
        );

        return QrsRescueStatus::FailedTooFewQrs;
    }

    if (static_cast<int>(rescue_qrs.size()) > cfg.max_qrs_in_bin) {
        out_rescue_bpm = ComputeBpmByCount(rescue_qrs, t_start_sec, t_end_sec);

        LOGGER_WARN(
            "[QRS_RESCUE_VALIDATE_FAIL] reason=too_many_qrs "
            "range=[{:.3f},{:.3f}) count={} max_count={} bpm={:.3f}",
            t_start_sec,
            t_end_sec,
            static_cast<int>(rescue_qrs.size()),
            cfg.max_qrs_in_bin,
            out_rescue_bpm
        );

        return QrsRescueStatus::FailedTooManyQrs;
    }

    out_rescue_bpm = ComputeBpm(rescue_qrs, fs);

    if (!IsFinite(out_rescue_bpm)) {
        out_rescue_bpm = ComputeBpmByCount(rescue_qrs, t_start_sec, t_end_sec);
    }

    if (cfg.enable_bpm_range_check) {
        if (!IsFinite(out_rescue_bpm) ||
            out_rescue_bpm < cfg.fetal_hr_min ||
            out_rescue_bpm > cfg.fetal_hr_max) {
            LOGGER_WARN(
                "[QRS_RESCUE_VALIDATE_FAIL] reason=bpm_out_of_range "
                "range=[{:.3f},{:.3f}) bpm={:.3f} min={:.3f} max={:.3f}",
                t_start_sec,
                t_end_sec,
                out_rescue_bpm,
                cfg.fetal_hr_min,
                cfg.fetal_hr_max
            );

            return QrsRescueStatus::FailedBpmOutOfRange;
        }
    }

    // RR 合法性检查：允许少量异常 RR，避免一个边界误检否掉整段
    if (rescue_qrs.size() >= 2) {
        std::vector<int> sorted = SortUnique(rescue_qrs);

        int bad_rr_count = 0;

        for (size_t i = 1; i < sorted.size(); ++i) {
            const double rr_sec =
                static_cast<double>(sorted[i] - sorted[i - 1]) / static_cast<double>(fs);

            if (rr_sec < cfg.rr_min_sec || rr_sec > cfg.rr_max_sec) {
                bad_rr_count++;

                LOGGER_WARN(
                    "[QRS_RESCUE_RR_WARN] range=[{:.3f},{:.3f}) "
                    "i={} q_prev={} q_curr={} rr_sec={:.6f} "
                    "rr_min={:.6f} rr_max={:.6f} bad_rr_count={}",
                    t_start_sec,
                    t_end_sec,
                    static_cast<int>(i),
                    sorted[i - 1],
                    sorted[i],
                    rr_sec,
                    cfg.rr_min_sec,
                    cfg.rr_max_sec,
                    bad_rr_count
                );
            }
        }

        if (bad_rr_count > cfg.max_bad_rr_allowed) {
            LOGGER_WARN(
                "[QRS_RESCUE_VALIDATE_FAIL] reason=too_many_bad_rr "
                "range=[{:.3f},{:.3f}) bad_rr_count={} max_bad_rr_allowed={}",
                t_start_sec,
                t_end_sec,
                bad_rr_count,
                cfg.max_bad_rr_allowed
            );

            return QrsRescueStatus::FailedRrInvalid;
        }
    }

    out_rr_cv = ComputeRrCv(rescue_qrs, fs);

    if (cfg.enable_rr_cv_check && IsFinite(out_rr_cv)) {
        if (out_rr_cv > cfg.max_rr_cv) {
            LOGGER_WARN(
                "[QRS_RESCUE_VALIDATE_FAIL] reason=rr_cv_invalid "
                "range=[{:.3f},{:.3f}) rr_cv={:.6f} max={:.6f}",
                t_start_sec,
                t_end_sec,
                out_rr_cv,
                cfg.max_rr_cv
            );

            return QrsRescueStatus::FailedRrCvInvalid;
        }
    }

    if (cfg.enable_context_bpm_check &&
        IsFinite(context_bpm) &&
        IsFinite(out_rescue_bpm)) {
        const double jump = std::abs(out_rescue_bpm - context_bpm);

        if (jump > cfg.max_bpm_jump) {
            LOGGER_WARN(
                "[QRS_RESCUE_VALIDATE_FAIL] reason=bpm_jump "
                "range=[{:.3f},{:.3f}) rescue_bpm={:.3f} context_bpm={:.3f} "
                "jump={:.3f} max={:.3f}",
                t_start_sec,
                t_end_sec,
                out_rescue_bpm,
                context_bpm,
                jump,
                cfg.max_bpm_jump
            );

            return QrsRescueStatus::FailedBpmJump;
        }
    }

    out_maternal_overlap = ComputeMaternalOverlapRatio(
        rescue_qrs,
        maternal_qrs_global,
        cfg.maternal_overlap_tol_sec,
        fs
    );

    if (cfg.enable_maternal_overlap_check) {
        if (IsFinite(out_maternal_overlap) &&
            out_maternal_overlap > cfg.max_maternal_overlap) {
    
            std::string overlap_dbg = BuildMaternalOverlapDebugString(
                rescue_qrs,
                maternal_qrs_global,
                cfg.maternal_overlap_tol_sec,
                fs
            );
    
            std::string qrs_str;
            qrs_str += "[";
            for (size_t kk = 0; kk < rescue_qrs.size(); ++kk) {
                if (kk > 0) qrs_str += ", ";
                qrs_str += std::to_string(rescue_qrs[kk]);
            }
            qrs_str += "]";
    
            LOGGER_WARN(
                "[QRS_RESCUE_VALIDATE_FAIL] reason=maternal_like "
                "range=[{:.3f},{:.3f}) overlap={:.6f} max={:.6f} "
                "rescue_count={} rescue_bpm={:.3f} rr_cv={:.4f} rescue_qrs={} detail={}",
                t_start_sec,
                t_end_sec,
                out_maternal_overlap,
                cfg.max_maternal_overlap,
                static_cast<int>(rescue_qrs.size()),
                out_rescue_bpm,
                out_rr_cv,
                qrs_str,
                overlap_dbg
            );
    
            return QrsRescueStatus::FailedMaternalLike;
        }
    }

    return QrsRescueStatus::RescuedByNextWindow;
}

bool QrsOverlapRescue::IsFinite(double x)
{
    return std::isfinite(x);
}

const char* QrsOverlapRescue::StatusToString(QrsRescueStatus status)
{
    switch (status) {
    case QrsRescueStatus::NotNeeded:
        return "NotNeeded";
    case QrsRescueStatus::RescuedByNextWindow:
        return "RescuedByNextWindow";
    case QrsRescueStatus::FailedNeedBridge:
        return "FailedNeedBridge";
    case QrsRescueStatus::FailedNoCandidate:
        return "FailedNoCandidate";
    case QrsRescueStatus::FailedTooFewQrs:
        return "FailedTooFewQrs";
    case QrsRescueStatus::FailedTooManyQrs:
        return "FailedTooManyQrs";
    case QrsRescueStatus::FailedBpmOutOfRange:
        return "FailedBpmOutOfRange";
    case QrsRescueStatus::FailedRrInvalid:
        return "FailedRrInvalid";
    case QrsRescueStatus::FailedRrCvInvalid:
        return "FailedRrCvInvalid";
    case QrsRescueStatus::FailedBpmJump:
        return "FailedBpmJump";
    case QrsRescueStatus::FailedMaternalLike:
        return "FailedMaternalLike";
    default:
        return "Unknown";
    }
}
}
 // namespace OfflineSliding

DEFAULT_NAMESPACE_END
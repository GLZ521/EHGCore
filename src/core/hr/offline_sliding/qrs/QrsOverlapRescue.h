#ifndef QRSOVERLAPRESCUE_H_
#define QRSOVERLAPRESCUE_H_


#pragma once
#include "core/hr/offline_sliding/qrs/QrsOverlapRescue.h"
#include "core/common/constant.h"
#include <vector>
#include <string>
#include <limits>

DEFAULT_NAMESPACE_BEGIN
namespace OfflineSliding {

/**
 * @brief Overlap Rescue 配置
 *
 * 设计目的：
 * 当前窗某个 5s bin 被判定为母心混入 / reject 后，
 * 不立即进行 RR bridge，而是优先使用下一窗 overlap 区域中的真实检测 QRS 进行替换。
 *
 * 典型场景：
 * 当前窗 i:     [0, 30)
 * 下一窗 i+1:   [5, 35)
 *
 * 当前窗最后 5s:
 *   [25, 30)
 *
 * 在下一窗中对应：
 *   [25, 30)，也就是下一窗的倒数第二个 5s bin。
 */
struct QrsOverlapRescueConfig {
    // 基础参数
    double bin_sec = 5.0;

    // 胎心生理范围
    double fetal_hr_min = 100.0;
    double fetal_hr_max = 180.0;

    // RR 合法范围
    double rr_min_sec = 0.25;
    double rr_max_sec = 0.65;

    // rescue bin 内 QRS 数量约束
    int min_qrs_in_bin = 5;
    int max_qrs_in_bin = 18;
    // rescue 段内允许少量 RR 异常，避免单个边界误检导致整段救回失败
    int max_bad_rr_allowed = 1;

    // RR 离散程度
    double max_rr_cv = 0.40;

    // 与前后上下文 BPM 的最大跳变
    // 第一版建议放宽，否则真实加速/减速容易被误杀
    double max_bpm_jump = 35.0;

    // 母心重叠判断
    double maternal_overlap_tol_sec = 0.06;
    double max_maternal_overlap = 0.35;

    // 替换后去重距离
    double fetal_min_dist_sec = 0.20;

    // 是否启用上下文 BPM 检查
    bool enable_context_bpm_check = true;

    // 是否启用母心重叠检查
    bool enable_maternal_overlap_check = true;

    // 是否启用 RR-CV 检查
    bool enable_rr_cv_check = true;

    // 是否启用严格 BPM 范围检查
    bool enable_bpm_range_check = true;

    // debug 输出
    bool verbose = false;
};

enum class QrsRescueStatus {
    NotNeeded = 0,
    RescuedByNextWindow,

    FailedNeedBridge,
    FailedNoCandidate,
    FailedTooFewQrs,
    FailedTooManyQrs,
    FailedBpmOutOfRange,
    FailedRrInvalid,
    FailedRrCvInvalid,
    FailedBpmJump,
    FailedMaternalLike
};

struct QrsRejectedSegment {
    /**
     * @brief 当前被 reject 的全局时间段，单位：秒
     *
     * 例如：
     * 当前窗起点为 30s，最后 5s 被 reject：
     * t_start_sec = 55.0
     * t_end_sec   = 60.0
     */
    double t_start_sec = 0.0;
    double t_end_sec = 0.0;

    /**
     * @brief 可选：bin index，仅用于日志定位
     */
    int bin_index = -1;

    /**
     * @brief 可选：reject 原因
     *
     * 例如：
     * "maternal_like"
     * "too_few_qrs"
     * "rejected_seg"
     */
    std::string reason;
};

struct QrsRescuedSegment {
    int bin_index = -1;

    double t_start_sec = 0.0;
    double t_end_sec = 0.0;

    std::string reason;

    QrsRescueStatus status = QrsRescueStatus::NotNeeded;

    std::vector<int> old_qrs;
    std::vector<int> rescue_qrs;
    std::vector<int> final_qrs;

    double old_bpm = std::numeric_limits<double>::quiet_NaN();
    double rescue_bpm = std::numeric_limits<double>::quiet_NaN();
    double context_bpm = std::numeric_limits<double>::quiet_NaN();
    double rr_cv = std::numeric_limits<double>::quiet_NaN();
    double maternal_overlap = std::numeric_limits<double>::quiet_NaN();

    bool NeedBridge() const {
        return status != QrsRescueStatus::RescuedByNextWindow &&
               status != QrsRescueStatus::NotNeeded;
    }
};

struct QrsOverlapRescueResult {
    std::vector<int> qrs_after_rescue;

    /**
     * @brief rescue 成功或失败的详细记录
     */
    std::vector<QrsRescuedSegment> segments;

    /**
     * @brief rescue 失败，需要进入 RR bridge 的段
     */
    std::vector<QrsRejectedSegment> segments_need_bridge;

    int rescue_success_count = 0;
    int rescue_failed_count = 0;
};

class QrsOverlapRescue {
public:
    /**
     * @brief 主入口：对 rejected segments 执行 overlap rescue
     *
     * @param rejected_segments 当前窗中被 reject 的全局时间段，通常是一个或多个 5s bin
     * @param current_qrs_global 当前已经拼接得到的全局胎心 QRS
     * @param next_qrs_global 下一窗真实检测得到的全局胎心 QRS
     * @param maternal_qrs_global 全局母心 QRS，可为空
     * @param fs 采样率
     * @param cfg 配置
     */
    static QrsOverlapRescueResult Rescue(
        const std::vector<QrsRejectedSegment>& rejected_segments,
        const std::vector<int>& current_qrs_global,
        const std::vector<int>& next_qrs_global,
        const std::vector<int>& maternal_qrs_global,
        int fs,
        const QrsOverlapRescueConfig& cfg = QrsOverlapRescueConfig()
    );

    static const char* StatusToString(QrsRescueStatus status);

private:
    static std::vector<int> ExtractQrsInRange(
        const std::vector<int>& qrs,
        double t_start_sec,
        double t_end_sec,
        int fs
    );

    static std::vector<int> ReplaceQrsInRange(
        const std::vector<int>& qrs_global,
        const std::vector<int>& replacement_qrs,
        double t_start_sec,
        double t_end_sec,
        int fs
    );

    static std::vector<int> SortUnique(
        const std::vector<int>& qrs
    );

    static std::vector<int> RemoveTooCloseQrs(
        const std::vector<int>& qrs,
        int min_dist_samples
    );

    static double ComputeBpm(
        const std::vector<int>& qrs,
        int fs
    );

    static double ComputeBpmByCount(
        const std::vector<int>& qrs,
        double t_start_sec,
        double t_end_sec
    );

    static double ComputeRrCv(
        const std::vector<int>& qrs,
        int fs
    );

    static double ComputeMaternalOverlapRatio(
        const std::vector<int>& fetal_qrs,
        const std::vector<int>& maternal_qrs,
        double tol_sec,
        int fs
    );

    static double ComputeContextBpm(
        const std::vector<int>& qrs_global,
        double t_start_sec,
        double t_end_sec,
        int fs
    );

    static QrsRescueStatus ValidateRescueQrs(
        const std::vector<int>& rescue_qrs,
        const std::vector<int>& maternal_qrs_global,
        double t_start_sec,
        double t_end_sec,
        double context_bpm,
        int fs,
        const QrsOverlapRescueConfig& cfg,
        double& out_rescue_bpm,
        double& out_rr_cv,
        double& out_maternal_overlap
    );

    static bool IsFinite(double x);
};

} // namespace OfflineSliding
DEFAULT_NAMESPACE_END

#endif 
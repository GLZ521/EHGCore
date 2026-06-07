/**
 * @file BadRunAnalyzer.h
 * @brief 对连续 bad bin run 做溯源分析，输出 BadRunDetail
 *        (ported from analyze_bad_runs_from_bins.m)
 */

#ifndef BAD_RUN_ANALYZER_H_
#define BAD_RUN_ANALYZER_H_
#pragma once

#include "core/common/constant.h"
#include "core/hr/offline_sliding/fhr/FhrBinContinuity.h"
#include "core/hr/offline_sliding/fhr/FhrGridBuilder.h"

#include <vector>
#include <string>
#include <cmath>
#include <limits>
#include <algorithm>
#include <numeric>

#include <Eigen/Dense>

DEFAULT_NAMESPACE_BEGIN
namespace OfflineSliding {

// ======================== 滑窗诊断信息 ========================

struct WinDiag {
    double out_start_sec = std::numeric_limits<double>::quiet_NaN();
    double out_end_sec   = std::numeric_limits<double>::quiet_NaN();
    double win_start_sec = 0.0;
    double win_end_sec   = 0.0;
    int    best_idx      = 0;
    int    refer_count   = 0;
    int    yc_count      = 0;
    int    new_qrs_count = 0;
    int    qrscf_count   = 0;
    double hr_med        = std::numeric_limits<double>::quiet_NaN();
};

// ======================== 坏 run 详情 ========================

struct BadRunDetail {
    int    run_id        = 0;
    int    bin_start     = 0;
    int    bin_end       = 0;
    double t0            = 0.0;
    double t1            = 0.0;
    double dur_sec       = 0.0;
    int    len_bins      = 0;

    int    n_raw         = 0;
    int    n_valid       = 0;
    double valid_ratio   = 0.0;
    double raw_med       = std::numeric_limits<double>::quiet_NaN();
    double valid_med     = std::numeric_limits<double>::quiet_NaN();
    double bin_hr_iqr_med = std::numeric_limits<double>::quiet_NaN();

    std::vector<int> overlap_win_idx;
    std::vector<int> best_idx_seq;
    int    best_switch_count = 0;

    std::vector<int> refer_count_seq;
    std::vector<int> yc_count_seq;
    std::vector<int> new_qrs_seq;
    std::vector<int> qrscf_count_seq;
    std::vector<double> hr_med_seq;

    std::string cause;
};

// ======================== Class ========================

/**
 * @brief 坏 run 溯源分析器
 *
 * 流程: 找出所有连续 bad bin run -> 收集 bin 级/beat 级/窗级统计
 *       -> 启发式归因 (8 种原因, 按优先级)
 */
class BadRunAnalyzer
{
public:
    BadRunAnalyzer() = default;
    ~BadRunAnalyzer() = default;

    /**
     * @brief 主方法: 分析 bad run
     * @param bin_info   FhrBinContinuity 输出的 bin 统计数组
     * @param dbg        FhrGridDebug (原始 beat 信息)
     * @param win_diag   外层滑窗诊断记录
     * @return vector<BadRunDetail>
     */
    std::vector<BadRunDetail> Analyze(const std::vector<BinInfo>& bin_info,
                                      const FhrGridDebug& dbg,
                                      const std::vector<WinDiag>& win_diag);

private:
    /**
     * @brief 启发式归因: 推断坏 run 的原因 (8 种, 按优先级)
     */
    std::string InferCause(double t0,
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
                           const std::vector<double>& overlap_win_dur);

    /** @brief 安全中值 (空 -> NaN) */
    double SafeMedian(const std::vector<double>& v);
    double SafeMedianInt(const std::vector<int>& v);

    /** @brief 安全最小值 (空 -> NaN) */
    double SafeMinInt(const std::vector<int>& v);

    /** @brief 计算中值 (omit NaN) */
    double CalcMedian(const std::vector<double>& data);
};

} // namespace OfflineSliding
DEFAULT_NAMESPACE_END

#endif // BAD_RUN_ANALYZER_H_

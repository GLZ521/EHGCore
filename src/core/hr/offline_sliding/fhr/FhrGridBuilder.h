/**
 * @file FhrGridBuilder.h
 * @brief 将 QRS 序列转换为稳健的固定栅格 FHR 显示曲线
 *        (ported from build_fhr_grid_robust.m)
 */

#ifndef FHR_GRID_BUILDER_H_
#define FHR_GRID_BUILDER_H_
#pragma once

#include "core/common/constant.h"

#include <vector>
#include <cmath>
#include <limits>
#include <algorithm>

#include <Eigen/Dense>

DEFAULT_NAMESPACE_BEGIN
namespace OfflineSliding {

// ======================== Config ========================

struct FhrGridConfig {
    double hr_min           = 100.0;   // 胎心下界 (bpm)
    double hr_max           = 180.0;   // 胎心上界 (bpm)
    double min_rr_sec       = 0.25;    // 最小 RR 间期 (秒)
    double max_rr_sec       = 0.65;    // 最大 RR 间期 (秒)
    int    local_med_win    = 5;       // 局部中值窗宽 (beat 数)
    double max_dev_bpm      = 18.0;    // 局部中值绝对偏差上限 (bpm)
    double max_dev_ratio    = 0.15;    // 局部中值相对偏差上限
    double max_interp_gap_sec = 1.8;   // 超过此间隙不插值 (秒)
    int    grid_med_win     = 3;       // 栅格中值平滑窗 (点)
    int    grid_mean_win    = 3;       // 栅格均值平滑窗 (点)
    bool   use_midpoint_time = true;   // RR 对应到中点时刻
    double out_fs           = 4.0;     // 输出栅格频率 (Hz)
};

// ======================== Output Structures ========================

struct FhrGridDebug {
    Eigen::VectorXd t_bpm_raw;         // 原始 BPM 时间
    Eigen::VectorXd bpm_raw;           // 原始 BPM 值
    std::vector<bool> valid_mask;      // 有效点掩码
};

struct FhrGridResult {
    Eigen::VectorXd t_grid;            // 时间轴 @ out_fs (默认 4Hz)
    Eigen::VectorXd fhr_grid;          // FHR 值 (NaN = 无效)
    FhrGridDebug dbg;
};

// ======================== Class ========================

/**
 * @brief 稳健 FHR 栅格构建器
 *
 * 流程: QRS差分 → BPM → 生理范围筛选 → 局部中值一致性筛选
 *       → 4Hz 栅格线性插值 → 禁止长间隙插值 → 首尾静默 NaN
 *       → movmedian + movmean 平滑
 */
class FhrGridBuilder
{
public:
    FhrGridBuilder() = default;
    ~FhrGridBuilder() = default;

    /**
     * @brief 主方法: 将 QRS 位置转换为固定栅格 FHR
     * @param qrs_positions  QRS 全局位置 (0-based sample index)
     * @param total_samples  信号总样本数 N
     * @param fs             采样率 (Hz)
     * @param cfg            配置参数 (可选, 使用默认值)
     * @return FhrGridResult  栅格 FHR 结果
     */
    FhrGridResult Build(const std::vector<int>& qrs_positions,
                        int total_samples,
                        double fs,
                        const FhrGridConfig& cfg = FhrGridConfig());

private:
    // -------- 内部工具方法 --------

    /**
     * @brief 对每个连续有限段分别做 movmedian + movmean 平滑
     *        避免 NaN 段之间相互串扰
     */
    Eigen::VectorXd SmoothFiniteSegments(const Eigen::VectorXd& x,
                                         int med_win,
                                         int mean_win);

    /**
     * @brief 线性插值 (类似 MATLAB interp1 'linear' + extrap=NaN)
     */
    Eigen::VectorXd LinearInterp(const Eigen::VectorXd& t_known,
                                 const Eigen::VectorXd& v_known,
                                 const Eigen::VectorXd& t_query);

    /**
     * @brief 计算 movmedian (滑动中值滤波)
     */
    Eigen::VectorXd CalcMovMedian(const Eigen::VectorXd& x, int win);
};

} // namespace OfflineSliding
DEFAULT_NAMESPACE_END

#endif // FHR_GRID_BUILDER_H_

/**
 * @file FhrBinContinuity.h
 * @brief 15s bin 级别质量评分与跨窗连续性约束
 *        (ported from apply_fhr_bin_continuity.m)
 */

#ifndef FHR_BIN_CONTINUITY_H_
#define FHR_BIN_CONTINUITY_H_
#pragma once

#include "core/common/constant.h"
#include "core/hr/offline_sliding/fhr/FhrGridBuilder.h"

#include <vector>
#include <cmath>
#include <limits>
#include <algorithm>
#include <string>

#include <Eigen/Dense>

DEFAULT_NAMESPACE_BEGIN
namespace OfflineSliding {

// ======================== Config ========================

struct FhrBinConfig {
    double bin_sec                = 15.0;   // bin 时长 (秒)
    int    min_valid_count_good   = 18;     // good 最少有效 beat 数
    int    min_valid_count_suspect = 10;    // suspect 最少有效 beat 数
    double min_valid_ratio_good   = 0.72;   // good 有效率下限
    double min_valid_ratio_suspect = 0.45;  // suspect 有效率下限
    double iqr_good_bpm          = 8.0;    // good IQR 上限 (bpm)
    double iqr_suspect_bpm       = 14.0;   // suspect IQR 上限 (bpm)
    double good_dev_bpm          = 10.0;   // good 前段偏差上限 (bpm)
    double suspect_dev_bpm       = 18.0;   // suspect 前段偏差上限 (bpm)
    double suspect_blend_alpha   = 0.70;   // blend 系数 (当前段占比)
    int    max_hold_bad_bins     = 1;      // 最多连续 hold 坏 bin 数
    double fill_short_hole_sec   = 2.0;    // 短间隙填补阈值 (秒)
};

// ======================== Enums & Structures ========================

enum class BinState { Good, Suspect, Bad };
enum class BinAction { Keep, Blend, HoldPrev, Mute };

struct BinInfo {
    double t0       = 0.0;
    double t1       = 0.0;
    int    n_raw    = 0;
    int    n_valid  = 0;
    double valid_ratio = 0.0;
    double hr_med   = std::numeric_limits<double>::quiet_NaN();
    double hr_iqr   = std::numeric_limits<double>::quiet_NaN();
    double dev_prev = std::numeric_limits<double>::quiet_NaN();
    BinState  state  = BinState::Bad;
    BinAction action = BinAction::Keep;
};

// ======================== Output Structure ========================

struct FhrBinResult {
    Eigen::VectorXd fhr_out;           // 修正后的 FHR 曲线
    std::vector<BinInfo> bin_info;     // 每个 bin 的统计信息
};

// ======================== Class ========================

/**
 * @brief FHR bin 级连续性控制器
 *
 * 流程: 15s bin 划分 → 每个 bin 统计 (有效数/有效率/中值/IQR/前段偏差)
 *       → 三态判定 (good/suspect/bad)
 *       → 连续性动作 (keep/blend/hold_prev/mute)
 */
class FhrBinContinuity
{
public:
    FhrBinContinuity() = default;
    ~FhrBinContinuity() = default;

    /**
     * @brief 主方法: 对 FHR 栅格曲线施加 bin 级连续性约束
     * @param t_grid      时间轴 (from FhrGridBuilder)
     * @param fhr_grid    FHR 值 (from FhrGridBuilder)
     * @param dbg         FhrGridDebug (原始 beat 信息)
     * @param total_sec   总时长 (秒)
     * @param cfg         配置参数 (可选)
     * @return FhrBinResult 修正结果
     */
    FhrBinResult Apply(const Eigen::VectorXd& t_grid,
                       const Eigen::VectorXd& fhr_grid,
                       const FhrGridDebug& dbg,
                       double total_sec,
                       const FhrBinConfig& cfg = FhrBinConfig());

private:
    /**
     * @brief 填补短 NaN 间隙 (线性插值)
     * @param x            输入段
     * @param max_gap_pts  允许填补的最大间隙点数
     * @return 填补后的段
     */
    Eigen::VectorXd FillShortNanGaps(const Eigen::VectorXd& x, int max_gap_pts);

    /**
     * @brief 计算 IQR (Q3 - Q1)
     */
    double CalcIqr(const std::vector<double>& data);

    /**
     * @brief 计算中值
     */
    double CalcMedian(const std::vector<double>& data);
};

} // namespace OfflineSliding
DEFAULT_NAMESPACE_END

#endif // FHR_BIN_CONTINUITY_H_

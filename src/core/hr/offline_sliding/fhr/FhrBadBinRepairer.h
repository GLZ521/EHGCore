/**
 * @file FhrBadBinRepairer.h
 * @brief 对段级门控后的 FHR 曲线做可选桥接修复
 *        (ported from repair_fhr_bad_bins.m)
 */

#ifndef FHR_BAD_BIN_REPAIRER_H_
#define FHR_BAD_BIN_REPAIRER_H_
#pragma once

#include "core/common/constant.h"
#include "core/hr/offline_sliding/fhr/FhrBinContinuity.h"

#include <vector>
#include <cmath>
#include <limits>
#include <algorithm>

#include <Eigen/Dense>

DEFAULT_NAMESPACE_BEGIN
namespace OfflineSliding {

// ======================== Config ========================

struct FhrBridgeConfig {
    bool   enable_bridge       = false;  // 默认关闭, 诊断显示优先
    int    max_bridge_bins     = 1;      // 最多桥接连续 bad bin 数
    double max_bridge_dev_bpm  = 8.0;    // 前后 hr 偏差上限 (bpm)
    bool   smooth_after_bridge = false;  // 默认不平滑桥接段, 避免掩盖变异
};

// ======================== Output ========================

struct FhrRepairResult {
    Eigen::VectorXd fhr_grid;           // 修复后的 FHR
    std::vector<bool> bridge_mask;      // 桥接修复标识
};

// ======================== Class ========================

/**
 * @brief FHR 坏 bin 桥接修复器
 *
 * 关键原则:
 * 1) 桥接必须可关闭
 * 2) 桥接段必须可单独标识, 不能伪装成正常数据
 * 3) 默认建议在"诊断显示模式"下关闭桥接
 */
class FhrBadBinRepairer
{
public:
    FhrBadBinRepairer() = default;
    ~FhrBadBinRepairer() = default;

    /**
     * @brief 主方法: 对 FHR 曲线做可选桥接修复
     * @param t_grid    时间轴 (from FhrGridBuilder)
     * @param fhr_in    bin continuity 输出的 FHR
     * @param bin_info  bin 统计信息
     * @param cfg       桥接配置
     * @return FhrRepairResult
     */
    FhrRepairResult Repair(const Eigen::VectorXd& t_grid,
                           const Eigen::VectorXd& fhr_in,
                           const std::vector<BinInfo>& bin_info,
                           const FhrBridgeConfig& cfg = FhrBridgeConfig());

private:
    /**
     * @brief 只平滑非桥接段, 避免把桥接段和真实段混在一起
     * @param x            FHR 曲线
     * @param bridge_mask  桥接标识
     * @return 平滑后的曲线
     */
    Eigen::VectorXd SmoothNonbridgeSegments(const Eigen::VectorXd& x,
                                             const std::vector<bool>& bridge_mask);

    /**
     * @brief 计算滑动中值 (movmedian)
     */
    Eigen::VectorXd CalcMovMedian(const Eigen::VectorXd& x, int win);
};

} // namespace OfflineSliding
DEFAULT_NAMESPACE_END

#endif // FHR_BAD_BIN_REPAIRER_H_

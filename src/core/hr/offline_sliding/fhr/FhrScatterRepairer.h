/**
 * @file FhrScatterRepairer.h
 * @brief 对 hr_scatter_high 段做显示层局部修复
 *        (ported from repair_hr_scatter_runs_for_display.m)
 */

#ifndef FHR_SCATTER_REPAIRER_H_
#define FHR_SCATTER_REPAIRER_H_
#pragma once

#include "core/common/constant.h"
#include "core/hr/offline_sliding/fhr/BadRunAnalyzer.h"
#include "core/hr/offline_sliding/fhr/FhrGridBuilder.h"

#include <vector>
#include <string>
#include <cmath>
#include <limits>
#include <algorithm>

#include <Eigen/Dense>

DEFAULT_NAMESPACE_BEGIN
namespace OfflineSliding {

// ======================== Config ========================

struct FhrScatterConfig {
    bool   enable_scatter_repair = false;  // 默认关闭, 诊断模式优先
    int    anchor_min_pts        = 3;      // 前后至少各 3 个有效点
    double anchor_dev_bpm        = 10.0;   // 前后锚点中位差 <= 10 bpm 才允许修复
    double replace_dev_bpm       = 12.0;   // 偏离目标超 12 bpm 则替换
    int    max_repair_bins       = 2;      // 最多只修复 2 个 bin 的散乱段
};

// ======================== Output ========================

struct FhrScatterResult {
    Eigen::VectorXd fhr_grid;              // 修复后的 FHR
    std::vector<bool> scatter_mask;        // 散乱修复标识
};

// ======================== Class ========================

/**
 * @brief FHR 散乱段显示层修复器
 *
 * 设计原则:
 * 1) 不修改 qrs_global, 不影响检测层
 * 2) 只对 cause == "hr_scatter_high" 的坏段修复
 * 3) 必须有独立开关
 * 4) 修复段输出 scatter_mask, 绘图时必须与正常段区分
 */
class FhrScatterRepairer
{
public:
    FhrScatterRepairer() = default;
    ~FhrScatterRepairer() = default;

    /**
     * @brief 主方法: 对散乱段做显示层修复
     * @param t_grid      时间轴 (from FhrGridBuilder)
     * @param fhr_in      当前显示层曲线
     * @param dbg         FhrGridDebug (原始 beat 信息)
     * @param run_detail  BadRunAnalyzer 输出
     * @param cfg         散乱修复配置
     * @return FhrScatterResult
     */
    FhrScatterResult Repair(const Eigen::VectorXd& t_grid,
                            const Eigen::VectorXd& fhr_in,
                            const FhrGridDebug& dbg,
                            const std::vector<BadRunDetail>& run_detail,
                            const FhrScatterConfig& cfg = FhrScatterConfig());

private:
    /**
     * @brief 线性插值 (2 点 -> N 点)
     */
    Eigen::VectorXd LinearInterp(const Eigen::VectorXd& t_known,
                                 const Eigen::VectorXd& v_known,
                                 const Eigen::VectorXd& t_query);

    /**
     * @brief 计算中值 (omit NaN)
     */
    double CalcMedian(const std::vector<double>& data);
};

} // namespace OfflineSliding
DEFAULT_NAMESPACE_END

#endif // FHR_SCATTER_REPAIRER_H_

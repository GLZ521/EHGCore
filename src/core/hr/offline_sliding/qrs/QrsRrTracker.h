/**
 * @file QrsRrTracker.h
 * @brief QRS后处理 — 基于RR跟踪的去重复 / 补漏清洗
 *        (对应 MATLAB refine_qrs_with_rr_tracking.m)
 *
 * 流程:
 *   1) 从 yt1 矩阵构建跟踪包络 (FetalQrsEnhancer)
 *   2) 去除过近重复峰 (compare env amplitude)
 *   3) 对异常长RR搜索漏检峰 (最多2轮)
 */

#ifndef QRSRRTRACKER_H_
#define QRSRRTRACKER_H_

#pragma once

#include "core/hr/offline_sliding/config/OfflineSlidingConfig.h"

#include <Eigen/Dense>

#include <vector>

DEFAULT_NAMESPACE_BEGIN
namespace OfflineSliding {

/**
 * @brief 基于RR跟踪的QRS后处理器 (静态工具类)
 *
 * 两阶段:
 *   阶段1 — 去除间距 < clean_min_rr 的过近重复峰
 *   阶段2 — 在 gap > 1.55×rr_ref 处搜索漏检峰并插入
 */
class QrsRrTracker
{
public:
    QrsRrTracker() = delete;

    /**
     * @brief 主入口: 对QRS序列做RR跟踪清洗
     * @param qrs_raw  原始QRS位置 (0-based 采样点索引)
     * @param yt1      cfICA 输出矩阵 [n_src x N]，用于构建跟踪包络
     * @param fs       采样率 (Hz)
     * @return 修正后的QRS位置 (已排序去重)
     */
    static std::vector<int> Refine(const std::vector<int>& qrs_raw,
                                   const Eigen::MatrixXd& yt1,
                                   int fs);

private:
    // -------- 内部子步骤 --------

    /**
     * @brief 从 yt1 矩阵构建单通道跟踪包络
     *        对每路做 FetalQrsEnhancer::Enhance，再逐点取最大 + 平滑归一化
     */
    static Eigen::VectorXd BuildTrackingEnv(const Eigen::MatrixXd& yt1, int fs);

    /**
     * @brief 去除过近重复峰 (间距 < min_rr)
     *        两峰过近时保留 env 幅值更大者
     * @param qrs_in  输入QRS位置 (已排序)
     * @param env     跟踪包络
     * @param min_rr  最小RR间距 (采样点)
     * @return 清洗后的QRS位置
     */
    static std::vector<int> RemoveClosePeaks(const std::vector<int>& qrs_in,
                                             const Eigen::VectorXd& env,
                                             int min_rr);

    /**
     * @brief 单轮补漏: 在异常长RR中间搜索漏检峰
     * @param qrs_in  当前QRS位置
     * @param env     跟踪包络
     * @param fs      采样率
     * @return 补漏后的QRS位置
     */
    static std::vector<int> FillMissingBeats(const std::vector<int>& qrs_in,
                                             const Eigen::VectorXd& env,
                                             int fs);

    /**
     * @brief 统一 yt1 形状为 [n_src x N] (行数 <= 列数)
     *        若输入行 > 列则转置
     */
    static Eigen::MatrixXd NormalizeYt1Shape(const Eigen::MatrixXd& yt1);

    /**
     * @brief 计算局部参考RR (最近 hist_n 个间期的中值)
     */
    static double ComputeLocalRrRef(const std::vector<int>& rr,
                                    int current_idx,
                                    int hist_n);
};

} // namespace OfflineSliding
DEFAULT_NAMESPACE_END

#endif // QRSRRTRACKER_H_

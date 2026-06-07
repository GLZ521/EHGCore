/**
 * @file SourceDeduplicator.h
 * @brief 源信号去重器 (对应 MATLAB dis_spike_for_desample.m)
 *        基于零时延绝对相关的源去重策略
 */

#ifndef SOURCEDEDUPLICATOR_H_
#define SOURCEDEDUPLICATOR_H_

#pragma once

#include "core/hr/offline_sliding/config/OfflineSlidingConfig.h"

#include <Eigen/Dense>

#include <vector>
#include <cmath>

DEFAULT_NAMESPACE_BEGIN
namespace OfflineSliding {

/**
 * @brief 源去重结果
 */
struct DeduplicateResult
{
    Eigen::MatrixXd kept_sources;    ///< 去重后保留的源矩阵 [n_kept × N]
    std::vector<int> kept_indices;   ///< 保留的原始行索引 (0-based)
};

/**
 * @brief 基于零时延绝对相关的源信号去重器
 *
 * 输入多源信号矩阵 [n_src × N]，逐个比较绝对相关系数，
 * 去除高度相似的冗余源。
 * 设计为无状态静态工具类。
 */
class SourceDeduplicator
{
public:
    SourceDeduplicator() = delete;

    /**
     * @brief 对多源信号进行去重
     * @param sources  输入源矩阵 [n_src × N] (Eigen::MatrixXd)
     * @param corr_th  相关系数阈值，>= 此值视为重复 (默认使用配置值)
     * @param fs       采样率 (Hz)
     * @return DeduplicateResult 去重结果
     */
    static DeduplicateResult Deduplicate(const Eigen::MatrixXd& sources,
                                         double corr_th,
                                         int fs);

private:
    /**
     * @brief 提取去边缘后的有效信号段
     * @param row       单行信号 (1×N row vector from MatrixXd)
     * @param trim_win  边缘裁剪窗宽
     * @return 有效段 (VectorXd)，若无效则返回空向量
     */
    static Eigen::VectorXd GetValidSegment(const Eigen::VectorXd& row, int trim_win);
};

} // namespace OfflineSliding
DEFAULT_NAMESPACE_END

#endif // SOURCEDEDUPLICATOR_H_

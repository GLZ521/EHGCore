/**
 * @file SpikeDetector.h
 * @brief QRS候选峰检测器 (对应 MATLAB getspike_desample.m)
 *        流程: QRS增强 -> 多阈值回退findpeaks -> 峰位置细化 -> 候选评分
 */

#ifndef SPIKEDETECTOR_H_
#define SPIKEDETECTOR_H_

#pragma once

#include "core/hr/offline_sliding/config/OfflineSlidingConfig.h"
#include "core/hr/offline_sliding/qrs/FetalQrsEnhancer.h"

#include <Eigen/Dense>

#include <vector>
#include <cmath>
#include <algorithm>
#include <limits>

DEFAULT_NAMESPACE_BEGIN
namespace OfflineSliding {

/**
 * @brief Spike检测结果
 */
struct SpikeResult
{
    std::vector<int> peak_locs;    ///< 最优候选的QRS峰位置 (0-based)
    double           score;        ///< 最优候选得分
    double           threshold;    ///< 使用的阈值
    Eigen::VectorXd  enhanced;     ///< 增强后信号 (调试用)
};

/**
 * @brief 多阈值回退QRS候选峰检测器
 *
 * 对单通道信号进行QRS增强后，使用多阈值回退策略进行峰检测，
 * 并通过评分函数选出最优候选集。
 * 设计为无状态静态工具类。
 */
class SpikeDetector
{
public:
    SpikeDetector() = delete;

    /**
     * @brief 对单通道信号进行QRS候选峰检测
     * @param signal 输入信号 (Eigen::VectorXd)
     * @param fs     采样率 (Hz)
     * @return SpikeResult 检测结果
     */
    static SpikeResult Detect(const Eigen::VectorXd& signal, int fs);

private:
    // -------- 阈值系数 --------
    static constexpr double kThresholdFactors[] = {1.8, 1.4, 1.1, 0.9};
    static constexpr double kMinThreshold       = 0.05;
    static constexpr int    kMinPeaksRequired   = 8;
    static constexpr int    kMinRrRequired      = 5;

    // -------- 评分参数 --------
    static constexpr double kScoreRrCvWeight    = 2.0;
    static constexpr double kScoreRrCvBias      = 0.02;
    static constexpr double kScoreHrWeight      = 0.03;
    static constexpr double kScoreHrCenter      = 140.0;
    static constexpr double kScorePeakWeight    = 0.003;

    /**
     * @brief 简易findpeaks实现 (带 MinPeakHeight + MinPeakDistance)
     * @param signal         输入信号
     * @param min_peak_height 最小峰高度
     * @param min_peak_dist   最小峰间距 (采样点)
     * @return 峰位置索引 (0-based)
     */
    static std::vector<int> FindPeaks(const Eigen::VectorXd& signal,
                                      double min_peak_height,
                                      int min_peak_dist);

    /**
     * @brief 将候选峰位置映射回原始信号的局部绝对极值位置
     * @param signal       原始信号
     * @param locs         初始峰位置 (0-based)
     * @param refine_half  搜索半窗宽
     * @return 细化后的峰位置
     */
    static std::vector<int> RefinePeakLocations(const Eigen::VectorXd& signal,
                                                const std::vector<int>& locs,
                                                int refine_half);
};

} // namespace OfflineSliding
DEFAULT_NAMESPACE_END

#endif // SPIKEDETECTOR_H_

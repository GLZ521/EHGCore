/**
 * @file FetalQrsEnhancer.h
 * @brief 低采样率QRS增强工具类 (对应 MATLAB fetal_qrs_enhance_lowfs.m)
 *        流程: 中值去偏 -> 带通滤波(8-35Hz) -> 差分 -> 平方 -> 短窗移均 -> 归一化
 */

#ifndef FETALQRSENHANCER_H_
#define FETALQRSENHANCER_H_

#pragma once

#include "core/hr/offline_sliding/config/OfflineSlidingConfig.h"

#include <Eigen/Dense>

#include <vector>
#include <cmath>
#include <algorithm>

DEFAULT_NAMESPACE_BEGIN
namespace OfflineSliding {

/**
 * @brief 低采样率QRS包络增强器
 *
 * 被 SpikeDetector、QrsRrTracker、QrsRrPairRefiner 等模块复用。
 * 设计为无状态静态工具类，所有方法均为 static。
 */
class FetalQrsEnhancer
{
public:
    FetalQrsEnhancer() = delete;

    /**
     * @brief 对输入信号进行QRS包络增强
     * @param signal 原始信号 (Eigen::VectorXd)
     * @param fs     采样率 (Hz)
     * @return 归一化后的QRS包络信号 [0, 1]
     */
    static Eigen::VectorXd Enhance(const Eigen::VectorXd& signal, int fs);

private:
    // -------- 内部子步骤 --------

    /// 中值去偏
    static Eigen::VectorXd RemoveMedianBias(const Eigen::VectorXd& x);

    /// 带通滤波 (Butterworth 3阶, [f_low, f_high] Hz)
    static Eigen::VectorXd BandpassFilter(const Eigen::VectorXd& x, int fs,
                                          int f_low, int f_high);

    /// 差分
    static Eigen::VectorXd Differentiate(const Eigen::VectorXd& x);

    /// 平方
    static Eigen::VectorXd Square(const Eigen::VectorXd& x);

    /// 短窗移动均值积分
    static Eigen::VectorXd MovingWindowIntegrate(const Eigen::VectorXd& x, int win_len);

    /// 归一化到 [0, 1]
    static Eigen::VectorXd Normalize(const Eigen::VectorXd& x);
};

} // namespace OfflineSliding
DEFAULT_NAMESPACE_END

#endif // FETALQRSENHANCER_H_

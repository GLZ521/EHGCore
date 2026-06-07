/**
 * @file QrsToBpm.h
 * @brief QRS位置序列转BPM点序列 (对应 MATLAB qrs_to_bpm_points.m)
 */

#ifndef QRSTOBPM_H_
#define QRSTOBPM_H_

#pragma once

#include "core/common/constant.h"

#include <Eigen/Dense>

#include <vector>

DEFAULT_NAMESPACE_BEGIN
namespace OfflineSliding {

/**
 * @brief QRS位置 -> BPM 转换结果
 */
struct BpmResult
{
    Eigen::VectorXd t_bpm;    ///< 每个BPM点对应的时间 (秒)
    Eigen::VectorXd bpm_pts;  ///< BPM值序列
};

/**
 * @brief QRS到BPM的静态转换工具
 *
 * 将全局QRS采样点位置序列转换为对应的瞬时心率(BPM)序列。
 * 每个BPM值挂到后一个QRS峰时刻。
 */
class QrsToBpm
{
public:
    QrsToBpm() = delete;

    /**
     * @brief 将QRS位置转换为BPM点
     * @param qrs_global QRS峰全局位置 (0-based 采样点索引)
     * @param fs         采样率 (Hz)
     * @return BpmResult 包含时间和BPM值
     */
    static BpmResult Convert(const std::vector<int>& qrs_global, int fs);
};

} // namespace OfflineSliding
DEFAULT_NAMESPACE_END

#endif // QRSTOBPM_H_

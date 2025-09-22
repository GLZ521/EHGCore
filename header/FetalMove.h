#ifndef MOTION_DETECTION_H
#define MOTION_DETECTION_H

#include <vector>
#include <string>
#include <cmath>
#include <algorithm>
#include <numeric>


namespace MotionDetection {

/**
 * @brief 表示运动段的结构体
 */
struct MotionSegment {
    double start_time;  // 运动段起始时间（秒）
    double end_time;    // 运动段结束时间（秒）
    double duration;    // 运动段持续时间（秒，等于 end_time - start_time）
};

/**
 * @brief 计算向量数据的均值（样本均值）
 * @param data 输入数据向量
 * @return 数据的均值，若向量为空则返回 0.0
 */
double mean(const std::vector<double>& data);

/**
 * @brief 计算向量数据的样本方差（分母为 n-1）
 * @param data 输入数据向量
 * @return 数据的样本方差，若数据点少于2个则返回 0.0
 */
double var(const std::vector<double>& data);

bool read_txt_with_header(const string& file_path, const vector<string>& target_cols,  Eigen::MatrixXf& output,char delimiter = ',', bool enable_downsample = false, int downsample_step = 4);
/**
 * @brief 检测IMU数据中的运动段（基于加速度和角速度的方差阈值）
 * @param ax 加速度x分量序列（单位：g）
 * @param ay 加速度y分量序列（单位：g）
 * @param az 加速度z分量序列（单位：g）
 * @param gx 角速度x分量序列（单位：dps）
 * @param gy 角速度y分量序列（单位：dps）
 * @param gz 角速度z分量序列（单位：dps）
 * @param fs 采样率（Hz）
 * @param do_plot 是否启用可视化（需配合外部绘图工具，可选，默认false）
 * @return 检测到的运动段列表（按时间顺序排列）
 * @throws invalid_argument 当输入数据长度不一致或为空时抛出异常
 */
std::vector<MotionSegment> detect_motion_segments(
    const std::vector<double>& ax, 
    const std::vector<double>& ay, 
    const std::vector<double>& az,
    const std::vector<double>& gx, 
    const std::vector<double>& gy, 
    const std::vector<double>& gz,
    double fs, 
    bool do_plot = false
);

} // namespace MotionDetection

#endif // MOTION_DETECTION_H
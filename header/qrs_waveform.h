#ifndef QRS_WAVEFORM_H
#define QRS_WAVEFORM_H

#include <Eigen/Dense>
#include <vector>
#include <cmath>
#include <algorithm>
#include <iostream>

// 波形配置结构
typedef struct {
    double single_peak_threshold;  // 单峰检测阈值 (0-1)
    double amplitude_threshold;    // 振幅相对阈值 (0-1)
    double correlation_threshold;  // 相关性阈值 (0-1)
    int peak_window_ms;            // 单峰检测窗口(毫秒)
    int sampling_rate;             // 采样率(Hz)
    
    // 双峰检测参数
    int min_double_peak_interval;  // 最小双峰间隔(ms)
    int max_double_peak_interval;  // 最大双峰间隔(ms)
    double double_peak_similarity; // 双峰相似度阈值(0-1)
} WaveformConfig;

/**
 * @brief 波形平滑处理
 * 
 * @param waveform 输入波形 (列向量)
 * @param window_size 平滑窗口大小 (奇数)
 * @return Eigen::MatrixXf 平滑后的波形
 */
Eigen::MatrixXf smoothWaveform(const Eigen::MatrixXf& waveform, int window_size);

/**
 * @brief 检查波形是否为单峰
 * 
 * @param waveform 输入波形 (列向量)
 * @param config 波形配置
 * @return bool true表示单峰，false表示双峰
 */
bool is_single_peak(const Eigen::MatrixXf& waveform, const WaveformConfig& config);

/**
 * @brief 检查新波形是否应保存为标准波形
 * 
 * @param current_std 当前标准波形 (列向量)
 * @param new_waveform 新重建波形 (列向量)
 * @param config 波形配置
 * @return int 1表示应保存，0表示不应保存
 */
int should_save_new_waveform(
    const Eigen::MatrixXf& current_std,
    const Eigen::MatrixXf& new_waveform,
    const WaveformConfig& config
);

#endif // QRS_WAVEFORM_H
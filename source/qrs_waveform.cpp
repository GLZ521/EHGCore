#include "qrs_waveform.h"

using namespace Eigen;
using namespace std;

// 内部辅助函数声明
static int find_max_index(const MatrixXf& arr);
static double calculate_peak_amplitude(const MatrixXf& waveform);
static double calculate_correlation(const MatrixXf& w1, const MatrixXf& w2);
static double calculate_mean(const MatrixXf& arr);

// 波形平滑函数
MatrixXf smoothWaveform(const MatrixXf& waveform, int window_size) {
    if (waveform.size() == 0 || window_size < 1) return waveform;
    
    MatrixXf smoothed = MatrixXf::Zero(waveform.rows(), 1);
    int half_window = window_size / 2;
    
    for (int i = 0; i < waveform.rows(); i++) {
        double sum = 0.0;
        int count = 0;
        
        // 修正类型不匹配问题
        int start = std::max(0, i - half_window);
        int end = std::min(static_cast<int>(waveform.rows()-1), i + half_window);
        
        for (int j = start; j <= end; j++) {
            sum += waveform(j, 0);
            count++;
        }
        
        smoothed(i, 0) = sum / count;
    }
    
    return smoothed;
}

// 单峰检测函数
bool is_single_peak(const MatrixXf& waveform, const WaveformConfig& config) {
    if (waveform.size() == 0) return false;
    
    // 1. 平滑波形以减少噪声影响
    MatrixXf smoothed = smoothWaveform(waveform, 5);
    
    // 2. 找到所有局部极大值点
    vector<int> peak_indices;
    for (int i = 1; i < smoothed.rows() - 1; i++) {
        if (smoothed(i, 0) > smoothed(i-1, 0) && 
            smoothed(i, 0) > smoothed(i+1, 0)) {
            peak_indices.push_back(i);
        }
    }
    
    // 3. 如果没有峰或只有一个峰，直接返回单峰
    if (peak_indices.size() <= 1) {
        return true;
    }
    
    // 4. 计算主峰高度
    double max_val = smoothed.maxCoeff();
    
    // 5. 检查是否存在强度相近的双峰
    for (size_t i = 0; i < peak_indices.size(); i++) {
        for (size_t j = i + 1; j < peak_indices.size(); j++) {
            int idx1 = peak_indices[i];
            int idx2 = peak_indices[j];
            
            // 检查时间间隔是否在合理范围内
            int interval_ms = abs(idx2 - idx1) * 1000 / config.sampling_rate;
            if (interval_ms < config.min_double_peak_interval || 
                interval_ms > config.max_double_peak_interval) {
                continue;
            }
            
            // 检查振幅相似度
            double ratio1 = smoothed(idx1, 0) / max_val;
            double ratio2 = smoothed(idx2, 0) / max_val;
            
            if (ratio1 > config.double_peak_similarity && 
                ratio2 > config.double_peak_similarity) {
                // 发现强度相近的双峰
                return false;
            }
        }
    }
    
    // 6. 使用原始唯一性检查作为后备
    int max_idx = find_max_index(smoothed);
    double second_peak = 0.0;
    int window_samples = (config.peak_window_ms * config.sampling_rate) / 1000;
    int start = max(0, max_idx - window_samples);
    int end = min(static_cast<int>(smoothed.rows()), max_idx + window_samples);
    
    for (int i = start; i < end; i++) {
        if (i == max_idx) continue;
        if (smoothed(i, 0) > second_peak) {
            second_peak = smoothed(i, 0);
        }
    }
    
    double uniqueness = 1.0 - (second_peak / max_val);
    return uniqueness >= config.single_peak_threshold;
}

// 主决策函数
int should_save_new_waveform(
    const MatrixXf& current_std,
    const MatrixXf& new_waveform,
    const WaveformConfig& config
) {
    // 1. 如果没有当前标准波形，总是保存新波形
    if (current_std.size() == 0) {
        return 1;
    }
    
    // 2. 检查新波形是否为单峰
    if (!is_single_peak(new_waveform, config)) {
        return 0;
    }
    
    // 3. 计算振幅和相关性
    double new_amplitude = calculate_peak_amplitude(new_waveform);
    double std_amplitude = calculate_peak_amplitude(current_std);
    double correlation = calculate_correlation(new_waveform, current_std);
    
    // 4. 检查振幅是否足够
    if (new_amplitude < std_amplitude * config.amplitude_threshold) {
        return 0;
    }
    
    // 5. 检查相关性是否足够
    if (correlation < config.correlation_threshold) {
        return 0;
    }
    
    return 1;
}

// 辅助函数：找到向量中最大值的索引
static int find_max_index(const MatrixXf& arr) {
    if (arr.size() == 0) return -1;
    
    int max_idx = 0;
    double max_val = arr(0, 0);
    
    for (int i = 1; i < arr.rows(); i++) {
        if (arr(i, 0) > max_val) {
            max_val = arr(i, 0);
            max_idx = i;
        }
    }
    return max_idx;
}

// 辅助函数：计算波形峰值振幅
static double calculate_peak_amplitude(const MatrixXf& waveform) {
    if (waveform.size() == 0) return 0.0;
    return waveform.maxCoeff();
}

// 辅助函数：计算两个波形的相关系数
static double calculate_correlation(const MatrixXf& w1, const MatrixXf& w2) {
    int min_len = min(w1.rows(), w2.rows());
    if (min_len == 0) return 0.0;
    
    double mean1 = calculate_mean(w1);
    double mean2 = calculate_mean(w2);
    
    double numerator = 0.0;
    double denom1 = 0.0;
    double denom2 = 0.0;
    
    for (int i = 0; i < min_len; i++) {
        double dev1 = w1(i, 0) - mean1;
        double dev2 = w2(i, 0) - mean2;
        
        numerator += dev1 * dev2;
        denom1 += dev1 * dev1;
        denom2 += dev2 * dev2;
    }
    
    if (denom1 == 0 || denom2 == 0) return 0.0;
    
    return numerator / (sqrt(denom1) * sqrt(denom2));
}

// 辅助函数：计算向量平均值
static double calculate_mean(const MatrixXf& arr) {
    if (arr.size() == 0) return 0.0;
    
    double sum = 0.0;
    for (int i = 0; i < arr.rows(); i++) {
        sum += arr(i, 0);
    }
    return sum / arr.rows();
}
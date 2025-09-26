#include <vector>
#include <algorithm>
#include <cmath>
#include <Eigen/Dense>
#include <iostream>
#include <fstream>
#include <stdexcept>
#include <deque>
#include "warning.h"


// 计算心率时使用的参数
/*const int RR_INTERVALS_COUNT = 12;   // 用于计算心率的RR间期数量
const int SKIP_INTERVALS = 1;        // 跳过的最小和最大值数量
enum WarningFlags {
    FY = 0,        // 胎心上下限报警
    MY = 1,        // 母心上下限报警
    LOW_TR = 2,    // 胎心低变异性
    LOW_FA = 3,    // 胎心无变异的心动过速
    LOW_SL = 4,    // 胎心伴有减速的低心率变异
    FA_SL = 5,     // 胎心伴有减速的心动过速
    SL_LOW = 6,    // 胎心无变异的心动过缓
    BJ = 7,        // 胎心无变异的多发变异减速
    WJ = 8,        // 胎心无变异的反复性晚减
    PROLONGED_DECEL = 9,      // 延长减速报警（新增）
    MATERNAL_FETAL_CLOSE_WITH_DECEL = 10  // 母胎心率接近伴延长减速（新增）
};*/

void convertRPeaksToTimes(double fs, const Eigen::MatrixXi& r_peaks_matrix, std::vector<double>& r_peak_times) {
    r_peak_times.clear();
    int num_peaks = r_peaks_matrix.rows();
    if (num_peaks == 0) {
        throw std::invalid_argument("R波矩阵为空");
    }
    
    for (int i = 0; i < num_peaks; ++i) {
        r_peak_times.push_back(static_cast<double>(r_peaks_matrix(i, 0)) / fs);
    }
}

void calculateHeartRatePerSecond(const std::vector<double>& r_peak_times, 
                                std::vector<double>& heart_rates_per_second) {
    const int RR_INTERVALS_COUNT = 5;  // 使用的RR间期数量
    const int SKIP_INTERVALS = 1;      // 跳过的异常间期数
    
    heart_rates_per_second.clear();
    const int num_peaks = r_peak_times.size();
    
    if (num_peaks < RR_INTERVALS_COUNT + 2 * SKIP_INTERVALS + 1) {
        throw std::invalid_argument("R波数量不足，无法计算心率");
    }

    // 步骤1: 计算每个R波时间点的心率值 (基于滑动窗口)
    std::vector<double> heart_rates_at_peaks(num_peaks, 0.0);
    double first_valid_hr = 0.0;
    bool first_found = false;

    for (int i = RR_INTERVALS_COUNT + SKIP_INTERVALS; i < num_peaks; ++i) {
        std::vector<double> rr_intervals;
        
        for (int j = 0; j <= RR_INTERVALS_COUNT + 2 * SKIP_INTERVALS - 1; ++j) {
            int idx = i - j;
            if (idx > 0) {
                rr_intervals.push_back(r_peak_times[idx] - r_peak_times[idx - 1]);
            }
        }

        if (rr_intervals.size() < RR_INTERVALS_COUNT + SKIP_INTERVALS) {
            continue;
        }

        // 排序并去除两端异常值
        std::sort(rr_intervals.begin(), rr_intervals.end());
        double sum = 0.0;
        int valid_intervals_count = rr_intervals.size() - 2 * SKIP_INTERVALS;
        for (int k = SKIP_INTERVALS; k < static_cast<int>(rr_intervals.size()) - SKIP_INTERVALS; ++k) {
            sum += rr_intervals[k];
        }
        
        // 计算平均心率
        heart_rates_at_peaks[i] = 60.0 / (sum / valid_intervals_count);
        
        if (!first_found) {
            first_valid_hr = heart_rates_at_peaks[i];
            first_found = true;
        }
    }

    // 填充前部数据
    if (first_found) {
        for (int i = 0; i < RR_INTERVALS_COUNT + SKIP_INTERVALS; ++i) {
            heart_rates_at_peaks[i] = first_valid_hr;
        }
    }

    // 步骤2: 计算信号总时长并确定每秒心率数组长度
    double total_duration = r_peak_times.back();
    int total_seconds = static_cast<int>(std::ceil(total_duration));
    heart_rates_per_second.resize(total_seconds, 0.0);
    
    // 步骤3: 对每秒进行心率计算
    for (int sec = 0; sec < total_seconds; ++sec) {
        double interval_start = sec;
        double interval_end = sec + 1.0;
        
        // 收集该秒区间内的心率值
        std::vector<double> valid_hr_in_second;
        
        for (int i = 0; i < num_peaks; ++i) {
            // 只使用有效心率值
            if (heart_rates_at_peaks[i] <= 0.0) continue;
            
            // 检查R波是否在该秒区间内
            if (r_peak_times[i] >= interval_start && r_peak_times[i] < interval_end) {
                valid_hr_in_second.push_back(heart_rates_at_peaks[i]);
            }
        }
        
        // 计算该秒的平均心率
        if (!valid_hr_in_second.empty()) {
            double sum_hr = 0.0;
            for (double hr : valid_hr_in_second) {
                sum_hr += hr;
            }
            heart_rates_per_second[sec] = sum_hr / valid_hr_in_second.size();
        } else {
            // 若无有效心率值，使用前一秒的值（若有）
            heart_rates_per_second[sec] = (sec > 0) ? heart_rates_per_second[sec - 1] : first_valid_hr;
        }
    }
}

int checkHeartRateThresholds(
    const std::vector<double>& heart_rates_per_second,
    double upper_threshold,
    double lower_threshold)
{
    // 使用标准库算法检查是否存在超出阈值的心率
    auto it = std::find_if(
        heart_rates_per_second.begin(),
        heart_rates_per_second.end(),
        [upper_threshold, lower_threshold](double hr) {
            return hr > upper_threshold || hr < lower_threshold;
        }
    );
    
    // 如果找到超出阈值的心率值，返回1，否则返回0
    return (it != heart_rates_per_second.end()) ? 1 : 0;
}

double calculateBaselineHeartRate(
    const std::vector<double>& heart_rates_per_second,
    double& amplitude)
{
    // 初始化输出参数
    amplitude = 0.0;
    
    if (heart_rates_per_second.empty()) {
        return 0.0;
    }
    
    // 复制数据以避免修改原数据
    std::vector<double> sorted_rates = heart_rates_per_second;
    
    // 移除非生理值（如0）
    sorted_rates.erase(std::remove_if(sorted_rates.begin(), sorted_rates.end(),
                                      [](double hr) { return hr < 40 || hr > 200; }),
                      sorted_rates.end());
    
    // 如果数据不足，使用全部数据
    if (sorted_rates.empty()) {
        sorted_rates = heart_rates_per_second;
    }
    
    // 计算心率摆动幅度（最大值-最小值）
    auto minmax = std::minmax_element(sorted_rates.begin(), sorted_rates.end());
    amplitude = *minmax.second - *minmax.first;
    
    // 排序以计算中位数
    std::sort(sorted_rates.begin(), sorted_rates.end());
    
    // 使用中位数作为基线值
    size_t n = sorted_rates.size();
    if (n % 2 == 1) {
        return sorted_rates[n / 2];
    } else {
        return (sorted_rates[n / 2 - 1] + sorted_rates[n / 2]) / 2.0;
    }
}

double calculateOscillationFrequency(
    const std::vector<double>& heart_rates_per_second,
    double& heart_rate_range,
    double upper_threshold = 5.0,
    double lower_threshold = 5.0,
    int window_size = 5)  // 新增：验证窗口大小（秒）
{
    // 初始化心率范围
    heart_rate_range = 0.0;
    
    if (heart_rates_per_second.empty()) {
        return 0.0;  // 空数据返回0
    }
    
    if (heart_rates_per_second.size() < 3) {
        // 数据点不足，无法检测极值
        auto result = std::minmax_element(heart_rates_per_second.begin(), 
                                         heart_rates_per_second.end());
        heart_rate_range = *result.second - *result.first;
        return 0.0;
    }
    
    // 计算心率的整体中值作为参考点
    std::vector<double> sorted_rates = heart_rates_per_second;
    std::sort(sorted_rates.begin(), sorted_rates.end());
    double median_hr = sorted_rates[sorted_rates.size() / 2];
    
    // 计算心率范围
    auto result = std::minmax_element(heart_rates_per_second.begin(), 
                                     heart_rates_per_second.end());
    heart_rate_range = *result.second - *result.first;
    
    // 存储候选极值点（位置和类型）
    struct ExtremaPoint {
        size_t index;
        bool is_max; // true=极大值, false=极小值
        double value;
    };
    std::vector<ExtremaPoint> candidate_extrema;
    
    // 1. 检测候选极值点
    for (size_t i = 1; i < heart_rates_per_second.size() - 1; ++i) {
        double prev = heart_rates_per_second[i - 1];
        double curr = heart_rates_per_second[i];
        double next = heart_rates_per_second[i + 1];
        
        // 检测局部极大值
        if (curr > prev && curr > next) {
            candidate_extrema.push_back({i, true, curr});
        }
        // 检测局部极小值
        else if (curr < prev && curr < next) {
            candidate_extrema.push_back({i, false, curr});
        }
    }
    
    // 2. 验证极值点：确保在指定窗口内是局部最值
    std::vector<ExtremaPoint> validated_extrema;
    for (const auto& candidate : candidate_extrema) {
        size_t start = (candidate.index > window_size) ? candidate.index - window_size : 0;
        size_t end = std::min(candidate.index + window_size, heart_rates_per_second.size() - 1);
        
        bool is_valid = true;
        
        // 检查是否在窗口内是极值
        if (candidate.is_max) {
            double max_in_window = *std::max_element(
                heart_rates_per_second.begin() + start,
                heart_rates_per_second.begin() + end + 1);
            
            // 要求是窗口内最大值且超过阈值
            if (max_in_window != candidate.value || 
                (candidate.value - median_hr) < upper_threshold) {
                is_valid = false;
            }
        } else {
            double min_in_window = *std::min_element(
                heart_rates_per_second.begin() + start,
                heart_rates_per_second.begin() + end + 1);
            
            // 要求是窗口内最小值且低于阈值
            if (min_in_window != candidate.value || 
                (median_hr - candidate.value) < lower_threshold) {
                is_valid = false;
            }
        }
        
        if (is_valid) {
            validated_extrema.push_back(candidate);
        }
    }
    
    // 3. 确保极值点交替出现并合并连续同类极值点
    std::deque<ExtremaPoint> filtered_extrema;
    
    for (const auto& extrema : validated_extrema) {
        if (filtered_extrema.empty()) {
            filtered_extrema.push_back(extrema);
            continue;
        }
        
        const auto& last = filtered_extrema.back();
        
        // 如果当前极值与上一个同类型，合并它们（保留更显著的那个）
        if (last.is_max == extrema.is_max) {
            if (last.is_max) {
                // 两个极大值：保留更大的
                if (extrema.value > last.value) {
                    filtered_extrema.pop_back();
                    filtered_extrema.push_back(extrema);
                }
            } else {
                // 两个极小值：保留更小的
                if (extrema.value < last.value) {
                    filtered_extrema.pop_back();
                    filtered_extrema.push_back(extrema);
                }
            }
        } else {
            // 不同类型，直接添加
            filtered_extrema.push_back(extrema);
        }
    }
    
    // 4. 计算有效振荡次数
    int extremaCount = 0;
    bool last_was_max = false;
    
    for (const auto& extrema : filtered_extrema) {
        // 第一个点总是有效
        if (extremaCount == 0) {
            extremaCount++;
            last_was_max = extrema.is_max;
            continue;
        }
        
        // 只计算交替出现的极值点
        if (extrema.is_max != last_was_max) {
            extremaCount++;
            last_was_max = extrema.is_max;
        }
    }
    
    // 振荡次数 = 极值点总数 / 2（每个振荡包含一个极大值和一个极小值）
    int oscillations = extremaCount / 2;
    
    // 计算总时间（分钟）
    double totalMinutes = heart_rates_per_second.size() / 60.0;
    
    if (totalMinutes <= 0.0) {
        return 0.0;  // 避免除零错误
    }
    
    // 计算摆动频率（次/分钟）
    return static_cast<double>(oscillations) / totalMinutes;
}

/**
 * @brief 检测胎心低变异性（参数化版本）
 * 
 * @param heart_rates_per_second 每秒心率数据
 * @param minutes_to_analyze 分析时长（分钟）
 * @param minutes_with_low_var 需要低变异性的分钟数
 * @param low_var_threshold 低变异性阈值（bpm）
 * @return int 1=检测到低变异性, 0=未检测到低变异性
 */
int detectLowVariability(
    const std::vector<double>& heart_rates_per_second,
    int minutes_to_analyze = 20,
    int minutes_with_low_var = 18,
    double low_var_threshold = 2.0)
{
    // 检查数据量是否足够
    int total_seconds = heart_rates_per_second.size();
    int total_minutes = total_seconds / 60;
    
    if (total_minutes < minutes_to_analyze) {
        // 数据不足，无法进行分析
        return 0;
    }
    
    int minutes_with_low_var_count = 0; // 满足条件的窗口计数
    
    // 分析每分钟的变异性
    for (int min_start = 0; min_start <= total_minutes - minutes_to_analyze; min_start++) {
        int low_var_count = 0; // 当前窗口内的低变异性分钟数
        
        // 分析窗口内的每分钟
        for (int min_offset = 0; min_offset < minutes_to_analyze; min_offset++) {
            int start_second = (min_start + min_offset) * 60;
            int end_second = start_second + 59;
            
            if (end_second >= total_seconds) {
                break; // 数据不足
            }
            
            // 提取当前分钟的心率数据
            std::vector<double> minute_rates(
                heart_rates_per_second.begin() + start_second,
                heart_rates_per_second.begin() + end_second + 1
            );
            
            // 计算当前分钟的变异性（最大-最小）
            auto minmax = std::minmax_element(minute_rates.begin(), minute_rates.end());
            double variability = *minmax.second - *minmax.first;
            
            // 检查是否小于阈值
            if (variability < low_var_threshold) {
                low_var_count++;
            }
        }
        
        // 检查当前窗口是否满足条件
        if (low_var_count >= minutes_with_low_var) {
            minutes_with_low_var_count++;
        }
    }
    
    // 如果至少有一个窗口满足条件，则返回1
    return (minutes_with_low_var_count > 0) ? 1 : 0;
}

/**
 * @brief 检测胎心心动过速（胎心＞160bpm持续10分钟以上）
 * 
 * @param heart_rates_per_second 每秒心率数据
 * @return int 1=检测到心动过速, 0=未检测到心动过速
 */
/**
 * @brief 检测胎心心动过速（参数化版本）
 * 
 * @param heart_rates_per_second 每秒心率数据
 * @param tachycardia_threshold 心动过速阈值（bpm）
 * @param min_duration_seconds 最小持续时间（秒）
 * @return int 1=检测到心动过速, 0=未检测到心动过速
 */
int detectTachycardia(
    const std::vector<double>& heart_rates_per_second,
    double tachycardia_threshold = 160.0,
    int min_duration_seconds = 600)
{
    // 检查数据量是否足够
    if (heart_rates_per_second.size() < min_duration_seconds) {
        return 0; // 数据不足，无法检测
    }
    
    int consecutive_seconds = 0; // 连续心动过速秒数
    int max_consecutive = 0;     // 最大连续心动过速秒数
    
    // 遍历所有心率数据
    for (size_t i = 0; i < heart_rates_per_second.size(); i++) {
        double hr = heart_rates_per_second[i];
        
        // 检查是否超过心动过速阈值
        if (hr > tachycardia_threshold) {
            consecutive_seconds++;
        } else {
            // 更新最大连续值
            if (consecutive_seconds > max_consecutive) {
                max_consecutive = consecutive_seconds;
            }
            consecutive_seconds = 0; // 重置计数器
        }
    }
    
    // 检查最后一段连续心动过速
    if (consecutive_seconds > max_consecutive) {
        max_consecutive = consecutive_seconds;
    }
    
    // 判断是否满足心动过速条件
    return (max_consecutive >= min_duration_seconds) ? 1 : 0;
}

int detectBradycardia(const std::vector<double>& heart_rates_per_second) {
    const double BRADYCARDIA_THRESHOLD = 110.0; // 心动过缓阈值（bpm）
    const int MIN_DURATION_SECONDS = 600;       // 最小持续时间（10分钟=600秒）
    
    // 检查数据量是否足够
    if (heart_rates_per_second.size() < MIN_DURATION_SECONDS) {
        return 0; // 数据不足10分钟，无法检测
    }
    
    int consecutive_seconds = 0; // 连续心动过缓秒数
    int max_consecutive = 0;     // 最大连续心动过缓秒数
    
    // 遍历所有心率数据
    for (size_t i = 0; i < heart_rates_per_second.size(); i++) {
        double hr = heart_rates_per_second[i];
        
        // 检查是否低于心动过缓阈值
        if (hr < BRADYCARDIA_THRESHOLD) {
            consecutive_seconds++;
        } else {
            // 更新最大连续值
            if (consecutive_seconds > max_consecutive) {
                max_consecutive = consecutive_seconds;
            }
            consecutive_seconds = 0; // 重置计数器
        }
    }
    
    // 检查最后一段连续心动过缓
    if (consecutive_seconds > max_consecutive) {
        max_consecutive = consecutive_seconds;
    }
    
    // 判断是否满足心动过缓条件
    return (max_consecutive >= MIN_DURATION_SECONDS) ? 1 : 0;
}

int countTachycardiaDuration(
    const std::vector<double>& heart_rates_per_second,
    double tachycardia_threshold = 160.0)
{
    const int TEN_MINUTES_SECONDS = 600; // 10分钟=600秒
    
    // 检查数据量是否足够
    if (heart_rates_per_second.size() < TEN_MINUTES_SECONDS) {
        return 0; // 数据不足10分钟，无法统计
    }
    
    // 获取最后10分钟的数据
    size_t start_index = heart_rates_per_second.size() - TEN_MINUTES_SECONDS;
    std::vector<double> last_10_min(
        heart_rates_per_second.begin() + start_index,
        heart_rates_per_second.end()
    );
    
    // 统计心动过速持续时间
    int tachycardia_duration = 0;
    
    for (double hr : last_10_min) {
        if (hr > tachycardia_threshold) {
            tachycardia_duration++;
        }
    }
    
    return tachycardia_duration;
}

/**
 * @brief 统计10分钟内心动过缓的持续时间
 * 
 * @param heart_rates_per_second 每秒心率数据
 * @param bradycardia_threshold 心动过缓阈值（bpm）
 * @return int 心动过缓持续时间（秒）
 */
int countBradycardiaDuration(
    const std::vector<double>& heart_rates_per_second,
    double bradycardia_threshold = 110.0)
{
    const int TEN_MINUTES_SECONDS = 600; // 10分钟=600秒
    
    // 检查数据量是否足够
    if (heart_rates_per_second.size() < TEN_MINUTES_SECONDS) {
        return 0; // 数据不足10分钟，无法统计
    }
    
    // 获取最后10分钟的数据
    size_t start_index = heart_rates_per_second.size() - TEN_MINUTES_SECONDS;
    std::vector<double> last_10_min(
        heart_rates_per_second.begin() + start_index,
        heart_rates_per_second.end()
    );
    
    // 统计心动过缓持续时间
    int bradycardia_duration = 0;
    
    for (double hr : last_10_min) {
        if (hr < bradycardia_threshold) {
            bradycardia_duration++;
        }
    }
    
    return bradycardia_duration;
}

void detectDecelerationEvents(
    const std::vector<double>& heart_rates_per_second,
    double baseline_hr,
    std::vector<double>& event_start_times,
    std::vector<double>& event_durations,
    std::vector<double>& event_magnitudes,
    double min_threshold_bpm = 15.0,
    int min_duration_sec = 15)
{
    // 清空输出向量
    event_start_times.clear();
    event_durations.clear();
    event_magnitudes.clear();
    
    int eventStartSec = -1;        // 事件开始时间（秒）
    double sumDrop = 0.0;          // 累计低于基线的值
    int currentDuration = 0;       // 当前事件持续时间
    
    // 预分配空间
    size_t estimatedEvents = heart_rates_per_second.size() / (min_duration_sec * 2);
    event_start_times.reserve(estimatedEvents);
    event_durations.reserve(estimatedEvents);
    event_magnitudes.reserve(estimatedEvents);

    for (int sec = 0; sec < heart_rates_per_second.size(); ++sec) {
        double currentHr = heart_rates_per_second[sec];
        double diff = baseline_hr - currentHr;
        
        // 满足减速条件（心率低于基线阈值）
        if (diff >= min_threshold_bpm) {
            if (eventStartSec == -1) {
                // 新事件开始
                eventStartSec = sec;
                sumDrop = 0.0;
                currentDuration = 0;
            }
            
            sumDrop += diff;
            currentDuration++;
        } 
        // 事件结束条件（当前点不满足条件但存在事件中）
        else if (eventStartSec != -1) {
            // 当前事件结束
            if (currentDuration >= min_duration_sec) {
                double avgDrop = sumDrop / currentDuration;
                event_start_times.push_back(static_cast<double>(eventStartSec));
                event_durations.push_back(static_cast<double>(currentDuration));
                event_magnitudes.push_back(avgDrop);
            }
            
            // 重置事件状态
            eventStartSec = -1;
            currentDuration = 0;
            sumDrop = 0.0;
        }
    }
    
    // 处理信号末尾的事件
    if (eventStartSec != -1 && currentDuration >= min_duration_sec) {
        double avgDrop = sumDrop / currentDuration;
        event_start_times.push_back(static_cast<double>(eventStartSec));
        event_durations.push_back(static_cast<double>(currentDuration));
        event_magnitudes.push_back(avgDrop);
    }
}

void detectAccelerationEvents(
    const std::vector<double>& heart_rates_per_second,
    double baseline_hr,
    std::vector<double>& event_start_times,
    std::vector<double>& event_durations,
    std::vector<double>& event_magnitudes,
    double min_threshold_bpm = 10.0,
    int min_duration_sec = 10)
{
    // 清空输出向量
    event_start_times.clear();
    event_durations.clear();
    event_magnitudes.clear();
    
    int eventStartSec = -1;        // 事件开始时间（秒）
    double sumExceedance = 0.0;    // 累计超出基线的值
    int currentDuration = 0;       // 当前事件持续时间
    
    // 预分配空间（估算事件平均持续15秒）
    size_t estimatedEvents = heart_rates_per_second.size() / (min_duration_sec * 2);
    event_start_times.reserve(estimatedEvents);
    event_durations.reserve(estimatedEvents);
    event_magnitudes.reserve(estimatedEvents);

    for (int sec = 0; sec < heart_rates_per_second.size(); ++sec) {
        double currentHr = heart_rates_per_second[sec];
        double diff = currentHr - baseline_hr;
        
        // 满足加速条件（心率超出基线阈值）
        if (diff >= min_threshold_bpm) {
            if (eventStartSec == -1) {
                // 新事件开始
                eventStartSec = sec;
                sumExceedance = 0.0;
                currentDuration = 0;
            }
            
            sumExceedance += diff;
            currentDuration++;
        } 
        // 事件结束条件（当前点不满足条件但存在事件中）
        else if (eventStartSec != -1) {
            // 当前事件结束
            if (currentDuration >= min_duration_sec) {
                double avgExceedance = sumExceedance / currentDuration;
                event_start_times.push_back(static_cast<double>(eventStartSec));
                event_durations.push_back(static_cast<double>(currentDuration));
                event_magnitudes.push_back(avgExceedance);
            }
            
            // 重置事件状态
            eventStartSec = -1;
            currentDuration = 0;
            sumExceedance = 0.0;
        }
    }
    
    // 处理信号末尾的事件
    if (eventStartSec != -1 && currentDuration >= min_duration_sec) {
        double avgExceedance = sumExceedance / currentDuration;
        event_start_times.push_back(static_cast<double>(eventStartSec));
        event_durations.push_back(static_cast<double>(currentDuration));
        event_magnitudes.push_back(avgExceedance);
    }
}

// 减速类型枚举
/*enum DecelerationType {
    EARLY_DECELERATION = 0,    // 早期减速
    LATE_DECELERATION = 1,     // 晚期减速
    VARIABLE_DECELERATION = 2, // 变异减速
    PROLONGED_DECELERATION = 3,// 延长减速
    UNCLASSIFIED_DECELERATION = 4 // 未分类减速
};*/

/**
 * @brief 使用宫缩开始时间和持续时间对减速事件进行分类
 * 
 * @param event_start_times 减速事件开始时间向量（秒）
 * @param event_durations 减速事件持续时间向量（秒）
 * @param event_magnitudes 减速事件幅度向量（bpm）
 * @param contraction_events 宫缩事件矩阵（N×2），每行包含：
 *        [开始时间, 持续时间]
 * @return Eigen::MatrixXd 减速事件分类矩阵（M×5），每行包含：
 *         [开始时间, 持续时间, 幅度, 减速类型, 相关宫缩ID]
 */
Eigen::MatrixXd classifyDecelerations(
    const std::vector<double>& event_start_times,
    const std::vector<double>& event_durations,
    const std::vector<double>& event_magnitudes,
    const Eigen::MatrixXd& contraction_events)
{
    const int num_decelerations = event_start_times.size();
    Eigen::MatrixXd deceleration_matrix(num_decelerations, 5);
    
    // 如果没有减速事件，返回空矩阵
    if (num_decelerations == 0) {
        return Eigen::MatrixXd(0, 5);
    }
    
    // 如果没有宫缩事件，所有减速都标记为变异减速
    if (contraction_events.rows() == 0) {
        for (int i = 0; i < num_decelerations; i++) {
            deceleration_matrix(i, 0) = event_start_times[i]; // 开始时间
            deceleration_matrix(i, 1) = event_durations[i]; // 持续时间
            deceleration_matrix(i, 2) = event_magnitudes[i]; // 幅度
            deceleration_matrix(i, 3) = VARIABLE_DECELERATION; // 类型
            deceleration_matrix(i, 4) = -1; // 无相关宫缩
        }
        return deceleration_matrix;
    }
    
    // 分类参数（可根据医学标准调整）
    const double EARLY_DECEL_THRESHOLD = 0.2; // 早期减速时间差阈值（宫缩开始时间的比例）
    const double LATE_DECEL_THRESHOLD = 0.8;   // 晚期减速时间差阈值（宫缩开始时间的比例）
    const double VARIABLE_DECEL_DURATION_MIN = 15.0; // 变异减速最短持续时间
    const double VARIABLE_DECEL_DURATION_MAX = 60.0; // 变异减速最长持续时间
    const double PROLONGED_DECEL_MIN_DURATION = 120.0; // 延长减速最短持续时间
    
    for (int i = 0; i < num_decelerations; i++) {
        double start_time = event_start_times[i];
        double duration = event_durations[i];
        double magnitude = event_magnitudes[i];
        
        // 默认设为未分类
        int decel_type = UNCLASSIFIED_DECELERATION;
        int best_contraction_idx = -1;
        double min_time_diff = 1e9;
        
        // 查找与当前减速事件最相关的宫缩事件
        for (int j = 0; j < contraction_events.rows(); j++) {
            double contraction_start = contraction_events(j, 0);
            double contraction_duration = contraction_events(j, 1);
            double contraction_end = contraction_start + contraction_duration;
            
            // 计算减速开始时间与宫缩开始时间的差值
            double current_time_diff = std::abs(start_time - contraction_start);
            
            // 如果减速发生在宫缩期间或附近，考虑时间差
            if (start_time >= (contraction_start - 30) && start_time <= (contraction_end + 30)) {
                if (current_time_diff < min_time_diff) {
                    min_time_diff = current_time_diff;
                    best_contraction_idx = j;
                }
            }
        }
        
        // 根据相关宫缩事件分类减速
        if (best_contraction_idx >= 0) {
            double contraction_start = contraction_events(best_contraction_idx, 0);
            double contraction_duration = contraction_events(best_contraction_idx, 1);
            
            // 计算减速开始时间相对于宫缩开始时间的比例
            double relative_start = (start_time - contraction_start) / contraction_duration;
            
            // 早期减速：减速开始与宫缩开始同步
            if (relative_start <= EARLY_DECEL_THRESHOLD) {
                decel_type = EARLY_DECELERATION;
            }
            // 晚期减速：减速开始明显晚于宫缩开始
            else if (relative_start >= LATE_DECEL_THRESHOLD) {
                decel_type = LATE_DECELERATION;
            }
            // 变异减速：持续时间较短且形态多变
            else if (duration >= VARIABLE_DECEL_DURATION_MIN && 
                     duration <= VARIABLE_DECEL_DURATION_MAX) {
                decel_type = VARIABLE_DECELERATION;
            }
            // 延长减速：持续时间较长
            else if (duration >= PROLONGED_DECEL_MIN_DURATION) {
                decel_type = PROLONGED_DECELERATION;
            }
        }
        // 如果没有找到相关宫缩事件，根据持续时间分类
        else {
            if (duration >= PROLONGED_DECEL_MIN_DURATION) {
                decel_type = PROLONGED_DECELERATION;
            } else {
                decel_type = VARIABLE_DECELERATION;
            }
        }
        
        // 存储到矩阵
        deceleration_matrix(i, 0) = start_time;
        deceleration_matrix(i, 1) = duration;
        deceleration_matrix(i, 2) = magnitude;
        deceleration_matrix(i, 3) = decel_type;
        deceleration_matrix(i, 4) = best_contraction_idx; // 相关宫缩ID
    }
    
    return deceleration_matrix;
}

Eigen::MatrixXd extractLast20MinutesContractions(
    const Eigen::MatrixXd& contraction_events,
    int total_duration)
{
    const int twenty_minutes = 1200; // 20分钟=1200秒
    const int last_20_min_start = std::max(0, total_duration - twenty_minutes);
    
    // 存储符合条件的宫缩事件
    std::vector<int> valid_starts;
    std::vector<int> valid_durations;
    
    // 遍历所有宫缩事件
    for (int i = 0; i < contraction_events.rows(); i++) {
        int start_time = static_cast<int>(contraction_events(i, 0));
        int duration = static_cast<int>(contraction_events(i, 1));
        int end_time = start_time + duration;
        
        // 检查宫缩是否在最后20分钟内开始或结束
        if (end_time > last_20_min_start && start_time < total_duration) {
            // 计算调整后的开始时间（相对于最后20分钟的起始点）
            int adjusted_start = std::max(start_time, last_20_min_start) - last_20_min_start;
            
            // 计算实际在最后20分钟内的持续时间
            int adjusted_duration = std::min(end_time, total_duration) - 
                                  std::max(start_time, last_20_min_start);
            
            // 确保持续时间大于0
            if (adjusted_duration > 0) {
                valid_starts.push_back(adjusted_start);
                valid_durations.push_back(adjusted_duration);
            }
        }
    }
    
    // 创建新的宫缩事件矩阵
    Eigen::MatrixXd last_20_min_contractions(valid_starts.size(), 2);
    
    for (int i = 0; i < valid_starts.size(); i++) {
        last_20_min_contractions(i, 0) = valid_starts[i];
        last_20_min_contractions(i, 1) = valid_durations[i];
    }
    
    return last_20_min_contractions;
}

/**
 * @brief 分析宫缩与减速事件的关联情况
 * 
 * @param classified_decel 减速事件分类矩阵（M×5），每行包含：
 *        [开始时间, 持续时间, 幅度, 减速类型, 相关宫缩ID]
 * @param contraction_events 宫缩事件矩阵（N×2），每行包含：
 *        [开始时间, 持续时间]
 * @param has_variable_over_50 输出参数：是否存在50%以上宫缩伴有变异减速
 * @param has_late_over_50 输出参数：是否存在50%以上宫缩伴有晚期减速
 */
void analyzeContractionDecelerationAssociation(
    const Eigen::MatrixXd& classified_decel,
    const Eigen::MatrixXd& contraction_events,
    bool& has_variable_over_50,
    bool& has_late_over_50)
{
    // 初始化结果
    has_variable_over_50 = false;
    has_late_over_50 = false;
    
    const int num_contractions = contraction_events.rows();
    if (num_contractions == 0) {
        // 没有宫缩事件，无法分析
        return;
    }
    
    // 统计每个宫缩伴有的减速类型
    std::vector<int> variable_decel_count(num_contractions, 0);
    std::vector<int> late_decel_count(num_contractions, 0);
    
    // 遍历所有减速事件
    for (int i = 0; i < classified_decel.rows(); i++) {
        int decel_type = static_cast<int>(classified_decel(i, 3));
        int contraction_id = static_cast<int>(classified_decel(i, 4));
        
        // 只处理有相关宫缩的减速事件
        if (contraction_id >= 0 && contraction_id < num_contractions) {
            if (decel_type == VARIABLE_DECELERATION) {
                variable_decel_count[contraction_id]++;
            } else if (decel_type == LATE_DECELERATION) {
                late_decel_count[contraction_id]++;
            }
        }
    }
    
    // 统计伴有减速的宫缩数量
    int contractions_with_variable = 0;
    int contractions_with_late = 0;
    
    for (int i = 0; i < num_contractions; i++) {
        if (variable_decel_count[i] > 0) {
            contractions_with_variable++;
        }
        if (late_decel_count[i] > 0) {
            contractions_with_late++;
        }
    }
    
    // 计算比例
    double variable_ratio = static_cast<double>(contractions_with_variable) / num_contractions;
    double late_ratio = static_cast<double>(contractions_with_late) / num_contractions;
    
    // 设置结果
    has_variable_over_50 = (variable_ratio >= 0.5);
    has_late_over_50 = (late_ratio >= 0.5);
}

std::vector<int> classifyAccelerationEvents(
    const std::vector<double>& event_magnitudes,
    const std::vector<double>& event_durations)
{
    std::vector<int> types;
    
    // 确保输入向量大小一致
    if (event_magnitudes.size() != event_durations.size()) {
        std::cerr << "错误：幅度和持续时间向量大小不一致" << std::endl;
        return types;
    }
    
    // 分类阈值
    const double NORMAL_MAGNITUDE_THRESHOLD = 15.0; // 正常加速幅度阈值
    const int NORMAL_DURATION_THRESHOLD = 15;        // 正常加速持续时间阈值
    
    // 遍历所有加速事件
    for (size_t i = 0; i < event_magnitudes.size(); i++) {
        double magnitude = event_magnitudes[i];
        double duration = event_durations[i];
        
        // 分类逻辑
        if (magnitude >= NORMAL_MAGNITUDE_THRESHOLD && 
            duration >= NORMAL_DURATION_THRESHOLD) {
            types.push_back(1); // 正常加速
        } else {
            types.push_back(0); // 偶发加速
        }
    }
    
    return types;
}

int scoreFetalMovementAccelerations(
    const Eigen::MatrixXd& fmove_events,      // 胎动事件矩阵 [时间, 强度]
    const std::vector<double>& accel_starts,   // 加速事件开始时间
    const std::vector<double>& accel_durations,// 加速事件持续时间
    const std::vector<double>& accel_magnitudes,// 加速事件幅度
    double observation_window = 900.0,         // 胎动后观察窗口（秒），默认15分钟
    double min_strong_duration = 15.0,        // 强加速最小持续时间
    double min_strong_magnitude = 15.0         // 强加速最小幅度
)
{
    if (fmove_events.rows() == 0) return -1; // 无胎动事件
    
    // 统计各评分档次的数量
    int count_0 = 0; // 无加速
    int count_1 = 0; // 弱加速
    int count_2 = 0; // 强加速
    
    // 遍历每个胎动事件
    for (int i = 0; i < fmove_events.rows(); ++i) {
        double fmove_time = fmove_events(i, 0); // 胎动发生时间
        int event_score = 0; // 当前胎动事件的评分
        
        // 查找胎动后观察窗口内的加速事件
        for (size_t j = 0; j < accel_starts.size(); ++j) {
            double accel_start = accel_starts[j];
            
            // 加速发生在胎动之后且在观察窗口内
            if (accel_start >= fmove_time && accel_start <= fmove_time + observation_window) {
                double duration = accel_durations[j];
                double magnitude = accel_magnitudes[j];
                
                // 检查是否为强加速
                if (duration >= min_strong_duration && magnitude >= min_strong_magnitude) {
                    event_score = 2; // 强加速
                    break; // 找到强加速即可停止搜索
                } 
                // 弱加速（持续时间或幅度不足）
                else if (duration > 0 && magnitude > 0) {
                    // 只记录最高评分（弱加速）
                    event_score = std::max(event_score, 1);
                }
            }
        }
        
        // 统计各评分档次的数量
        if (event_score == 2) {
            count_2++;
        } else if (event_score == 1) {
            count_1++;
        } else {
            count_0++;
        }
    }
    
    // 使用投票法确定最终评分
    // 优先级：强加速 > 弱加速 > 无加速
    if (count_2 > 0) {
        return 2; // 只要有强加速事件就评为2分
    } else if (count_1 > 0) {
        return 1; // 没有强加速但有弱加速评为1分
    } else {
        return 0; // 完全没有加速评为0分
    }
}

using namespace FlexMatrix::Earth::Core ;
std::vector<FlexMatrix::Earth::Core::WaringFeature> warning_all_vector(
    double fs,
    const Eigen::MatrixXi& r_peaks_matrix,
    const Eigen::MatrixXi& r_peaks_matrix_m,
    const Eigen::MatrixXd& contraction_events,float M_max,float M_min,float f_max,float f_min)
{
    // 初始化警告标志向量（全部初始化为0）
    std::vector<WaringFeature> warning_flags;
    
    // 计算心率相关数据
    std::vector<double> r_peak_times;
    std::vector<double> r_peak_times_m;
    convertRPeaksToTimes(fs, r_peaks_matrix, r_peak_times);
    convertRPeaksToTimes(fs, r_peaks_matrix_m, r_peak_times_m);
    
    std::vector<double> heart_rates_per_second;
    std::vector<double> heart_rates_per_second_m;
    calculateHeartRatePerSecond(r_peak_times, heart_rates_per_second);
    calculateHeartRatePerSecond(r_peak_times_m, heart_rates_per_second_m);
    
    // 胎心和母心上下限报警
    
    // warning_flags[FY] = checkHeartRateThresholds(heart_rates_per_second, f_max, f_min);
    bool isWaring = (1 == checkHeartRateThresholds(heart_rates_per_second, f_max, f_min));
    warning_flags.push_back(WaringFeature(WarningType::FETAL_HRT,isWaring)) ;

    // warning_flags[MY] = checkHeartRateThresholds(heart_rates_per_second_m, M_max, M_min);
    isWaring = (1 == checkHeartRateThresholds(heart_rates_per_second_m, M_max, M_min));
    warning_flags.push_back(WaringFeature(WarningType::MOTHER_HRT,isWaring)) ;
    
    // 计算基线心率
    double amplitude;
    double baseline_hr = calculateBaselineHeartRate(heart_rates_per_second, amplitude);
    
    // 检测减速事件
    std::vector<double> event_start_times;
    std::vector<double> event_durations;
    std::vector<double> event_magnitudes;
    
    // 胎心低变异性检测
    if (heart_rates_per_second.size() >= 1200) {
        size_t start_index = heart_rates_per_second.size() - 1200;
        std::vector<double> last_20_minutes(
            heart_rates_per_second.begin() + start_index,
            heart_rates_per_second.end()
        );
        // warning_flags[LOW_TR] = detectLowVariability(last_20_minutes);
        isWaring = (1 == detectLowVariability(last_20_minutes));
        warning_flags.push_back(WaringFeature(WarningType::FETAL_HRT_LOW_VARIABILITY,isWaring)) ;
    }
    
    // 胎心无变异的心动过速
    if (heart_rates_per_second.size() >= 600) {
        size_t start_index = heart_rates_per_second.size() - 600;
        std::vector<double> last_10_minutes(
            heart_rates_per_second.begin() + start_index,
            heart_rates_per_second.end()
        );
        
        if (detectTachycardia(last_10_minutes) == 1) {
            // warning_flags[LOW_FA] = detectLowVariability(last_10_minutes, 10, 9, 2);
            isWaring = (1 == detectLowVariability(last_10_minutes, 10, 9, 2));
            warning_flags.push_back(WaringFeature(WarningType::FETAL_HRT_LOW_FAST,isWaring)) ;
        }
    }
    
    // 胎心伴有减速的低心率变异
    if (heart_rates_per_second.size() >= 600) {
        size_t start_index = heart_rates_per_second.size() - 600;
        std::vector<double> last_10_minutes(
            heart_rates_per_second.begin() + start_index,
            heart_rates_per_second.end()
        );
        
        detectDecelerationEvents(
            last_10_minutes, baseline_hr, 
            event_start_times, event_durations, event_magnitudes
        );
        
        if (!event_start_times.empty()) {
            // warning_flags[LOW_SL] = detectLowVariability(last_10_minutes, 10, 7, 2);
            isWaring = (1 == detectLowVariability(last_10_minutes, 10, 7, 2));
            warning_flags.push_back(WaringFeature(WarningType::FETAL_HRT_VARIABILITY_WITH_DECELERATION,isWaring)) ;
        }
    }
    
    // 胎心伴有减速的心动过速
    if (heart_rates_per_second.size() >= 600) {
        size_t start_index = heart_rates_per_second.size() - 600;
        std::vector<double> last_10_minutes(
            heart_rates_per_second.begin() + start_index,
            heart_rates_per_second.end()
        );
        
        int fast_time = countTachycardiaDuration(heart_rates_per_second);
        if (fast_time >= 420) {
            detectDecelerationEvents(
                last_10_minutes, baseline_hr, 
                event_start_times, event_durations, event_magnitudes
            );
            
            if (!event_start_times.empty()) {
                // warning_flags[FA_SL] = 1;
                warning_flags.push_back(WaringFeature(WarningType::FETAL_HRT_SLOW,true)) ;
            }
        }
    }
    
    // 胎心无变异的心动过缓
    if (heart_rates_per_second.size() >= 600) {
        size_t start_index = heart_rates_per_second.size() - 600;
        std::vector<double> last_10_minutes(
            heart_rates_per_second.begin() + start_index,
            heart_rates_per_second.end()
        );
        
        if (detectBradycardia(last_10_minutes) == 1) {
            // warning_flags[SL_LOW] = detectLowVariability(last_10_minutes, 10, 9, 2);
            isWaring = (1 == detectLowVariability(last_10_minutes, 10, 9, 2));
            warning_flags.push_back(WaringFeature(WarningType::FETAL_HRT_MULTIPLE_DECELERATION,isWaring)) ;
        }
    }
    
    // 胎心无变异的多发变异减速和反复性晚减
    if (heart_rates_per_second.size() >= 1200) {
        size_t start_index = heart_rates_per_second.size() - 1200;
        std::vector<double> last_20_minutes(
            heart_rates_per_second.begin() + start_index,
            heart_rates_per_second.end()
        );
        
        if (detectLowVariability(last_20_minutes, 20, 20, 5) == 1) {
            // 计算基线心率
            double amplitude;
            double baseline_hr = calculateBaselineHeartRate(heart_rates_per_second, amplitude);
            
            // 检测减速事件
            detectDecelerationEvents(
                last_20_minutes, baseline_hr, 
                event_start_times, event_durations, event_magnitudes
            );
            
            // 提取最后20分钟的宫缩数据
            int total_duration = heart_rates_per_second.size();
            Eigen::MatrixXd last_20_min_contractions = extractLast20MinutesContractions(
                contraction_events, total_duration);
            
            // 分类减速事件
            Eigen::MatrixXd classified_decel = classifyDecelerations(
                event_start_times, event_durations, event_magnitudes, 
                last_20_min_contractions);
            
            // 分析宫缩与减速的关联
            bool has_variable_over_50, has_late_over_50;
            analyzeContractionDecelerationAssociation(
                classified_decel, last_20_min_contractions,
                has_variable_over_50, has_late_over_50);
            
            // 设置警告标志
            // warning_flags[BJ] = has_variable_over_50 ? 1 : 0;
            warning_flags.push_back(WaringFeature(WarningType::FETAL_HRT_MULTIPLE_DECELERATION,has_variable_over_50)) ;

            // warning_flags[WJ] = has_late_over_50 ? 1 : 0;
            warning_flags.push_back(WaringFeature(WarningType::FETAL_HRT_REPEATED_LATE_DECELERATION,has_variable_over_50)) ;
        }
    }
    detectDecelerationEvents(
        heart_rates_per_second, baseline_hr, 
        event_start_times, event_durations, event_magnitudes
    );
    
    // ===== 新增报警1：延长减速报警 =====
    for (size_t i = 0; i < event_durations.size(); i++) {
        if (event_durations[i] >= 120.0) { // 120秒=2分钟
            // warning_flags[PROLONGED_DECEL] = 1;
            warning_flags.push_back(WaringFeature(WarningType::FETAL_HRT_PROLONGED_DECELERATION,true)) ;
            break; // 只要检测到一个就触发报警
        }
    }
    for (size_t i = 0; i < event_durations.size(); i++) {
        if (event_durations[i] >= 120.0) { // 120秒=2分钟
            // warning_flags[PROLONGED_DECEL] = 1;
            warning_flags.push_back(WaringFeature(WarningType::FETAL_HRT_PROLONGED_DECELERATION,true)) ;
            break; // 只要检测到一个就触发报警
        }
    }
    
    // ===== 新增报警2：母胎心率接近伴延长减速报警 =====
    if (heart_rates_per_second.size() >= 540) { // 至少9分钟数据
        size_t start_index = heart_rates_per_second.size() - 540;
        std::vector<double> last_9_min_fetal(
            heart_rates_per_second.begin() + start_index,
            heart_rates_per_second.end()
        );
        std::vector<double> last_9_min_maternal(
            heart_rates_per_second_m.begin() + start_index,
            heart_rates_per_second_m.end()
        );
        
        // 检查母胎心率是否接近（差值≤10bpm）
        int close_count = 0;
        for (size_t i = 0; i < last_9_min_fetal.size(); i++) {
            if (std::abs(last_9_min_fetal[i] - last_9_min_maternal[i]) <= 10.0) {
                close_count++;
            }
        }
        
        // 如果90%以上的时间心率接近
        if (close_count >= 0.9 * last_9_min_fetal.size()) {
            // 检查9分钟内是否有延长减速
            for (size_t i = 0; i < event_start_times.size(); i++) {
                if (event_durations[i] >= 120.0 && 
                    event_start_times[i] >= start_index) {
                    // warning_flags[MATERNAL_FETAL_CLOSE_WITH_DECEL] = 1;
                    warning_flags.push_back(WaringFeature(WarningType::MATERNAL_FETAL_HRT_CLOSE_WITH_PROLONGED_DECELERATION,true)) ;
                    break;
                }
            }
        }
    }

    return warning_flags;
}

std::vector<double> index_vector(
    double fs,
    const Eigen::MatrixXi& r_peaks_matrix,
    const Eigen::MatrixXd& contraction_events,
    const Eigen::MatrixXd& fmove_events
)
{
    std::vector<double> r_peak_times;
    convertRPeaksToTimes(fs, r_peaks_matrix, r_peak_times);
    std::vector<double> heart_rates_per_second;
    calculateHeartRatePerSecond(r_peak_times, heart_rates_per_second);
    double amplitude;//摆动幅度
    double heart_rate_range;
    double baseline_hr = calculateBaselineHeartRate(heart_rates_per_second, amplitude);//基线
    double frc = calculateOscillationFrequency(heart_rates_per_second,heart_rate_range);//摆动频率
    std::vector<double> index_vector1(13,0);
    index_vector1[0] = baseline_hr;//基线
    index_vector1[1] = amplitude;//摆动幅度
    index_vector1[2] = frc;//摆动频率
    std::vector<double> event_start_times_s;
    std::vector<double> event_durations_s;
    std::vector<double> event_magnitudes_s;
    detectDecelerationEvents(heart_rates_per_second, baseline_hr, event_start_times_s, event_durations_s, event_magnitudes_s);
    Eigen::MatrixXd classified_decel = classifyDecelerations(event_start_times_s, event_durations_s, event_magnitudes_s, contraction_events);
    std::vector<int> decel_counts(5, 0);
    for (int i = 0; i < classified_decel.rows(); i++) {
        int type = static_cast<int>(classified_decel(i, 3));
        if (type >= 0 && type < 5) decel_counts[type]++;
    }
    for (int i = 0; i < 5; i++){
        index_vector1[i+3] = decel_counts[i];//减速类型和数目
    }
    // 打印结果
    std::cout << "早期减速: " << decel_counts[0] << std::endl;
    std::cout << "晚期减速: " << decel_counts[1] << std::endl;
    std::cout << "变异减速: " << decel_counts[2] << std::endl;
    std::cout << "延长减速: " << decel_counts[3] << std::endl;
    std::cout << "未分类减速: " << decel_counts[4] << std::endl;

    std::vector<double> event_start_times_a;
    std::vector<double> event_durations_a;
    std::vector<double> event_magnitudes_a;
    detectAccelerationEvents(heart_rates_per_second, baseline_hr, event_start_times_a, event_durations_a, event_magnitudes_a);
    auto types = classifyAccelerationEvents(event_magnitudes_a, event_durations_a);
    double max_duration = *std::max_element(event_durations_a.begin(), event_durations_a.end());
    double max_magnitude = *std::max_element(event_magnitudes_a.begin(), event_magnitudes_a.end());
    int result = (std::find(types.begin(), types.end(), 1) != types.end()) ? 1 : 0;
    double move_d = (double)(fmove_events.size())/(double)(heart_rates_per_second.size())*20.0*60.0;
    index_vector1[8] = move_d;//胎动频率，单位为每20分钟
    index_vector1[9] = result;//加速类型
    index_vector1[10] = max_duration;//最长加速持续时间
    index_vector1[11] = max_magnitude;//最大加速幅度
    int fmove_a = scoreFetalMovementAccelerations(fmove_events,event_start_times_a, event_durations_a, event_magnitudes_a);
    index_vector1[12] = (double)fmove_a;//胎动后加速评分
    double move_r = (double)(event_start_times_a.size())/(double)(heart_rates_per_second.size())*20.0*60.0;
    index_vector1[13] = move_r;//加速频率，单位为每20分钟
    return index_vector1;
}


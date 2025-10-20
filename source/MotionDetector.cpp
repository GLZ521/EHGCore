#include "MotionDetector.h"
#include <cmath>
#include <algorithm>
#include <numeric>
#include <iostream>
#include <fstream>
#include <sstream>
#include <vector>
#include <string>
#include <thread>
#include <chrono>

using namespace std;

// ====================== 构造函数 ======================
MotionDetector::MotionDetector(int fs, int win_size, int step)
    : fs(fs), win_size(win_size), step(step) {
    // Th_acc = 0.0012;
    // Th_gyro = 26.6655;
}

// ====================== 工具函数 ======================
static double variance(const vector<double> &v) {
    if (v.empty()) return 0.0;
    double mean = accumulate(v.begin(), v.end(), 0.0) / v.size();
    double sum_sq = 0.0;
    for (double x : v) sum_sq += (x - mean) * (x - mean);
    return sum_sq / (v.size()-1);
}
static double mean(const vector<double>& data) {
    if (data.empty()) return 0.0;
    double sum = std::accumulate(data.begin(), data.end(), 0.0);
    return sum / static_cast<double>(data.size());
}

//求标准差（样本标准差，与 MATLAB std 默认行为一致）
static double stddev(const std::vector<double>& data) {
    if (data.size() <= 1) return 0.0;
    double mu = mean(data);
    double accum = 0.0;
    for (double x : data) {
        double diff = x - mu;
        accum += diff * diff;
    }
    return std::sqrt(accum / static_cast<double>(data.size() - 1));
}
// ====================== 主检测函数 ======================
vector<Segment> MotionDetector::detect(
    const vector<double> &ax_win,
    const vector<double> &ay_win,
    const vector<double> &az_win,
    const vector<double> &gx_win,
    const vector<double> &gy_win,
    const vector<double> &gz_win)
{
    vector<Segment> motion_segments;

    // 1?? 累积历史数据（去重拼接）
    if (history_number == 0) {
        history_number = 25;
    } else {
        history_number = history_number + 5;
    }
    //vector<double> a= history_ax;
    //cout << "Size: " << history_ax.size() << endl;
    //cout << a;

    //double a = history_ax;

    int N = history_number;
    if (N < win_size) return {}; // 数据长度不足

    // 2?? 计算加速度和角速度模长
    vector<double> acc_norm(win_size), gyro_norm(win_size);
    for (int i = 0; i < win_size; ++i) {
        acc_norm[i] = sqrt(ax_win[i]*ax_win[i] +
                           ay_win[i]*ay_win[i] +
                           az_win[i]*az_win[i]);
        gyro_norm[i] = sqrt(gx_win[i]*gx_win[i] +
                           gy_win[i]*gy_win[i] +
                           gz_win[i]*gz_win[i]);
    }

    // 3?? 内部滑窗方差计算（取最后一个滑窗）
    int num_win = (N - win_size) / step + 1;
    if (num_win <= 0) return {};

    int idx = num_win;
    int start = (idx-1) * step;
    vector<double> win_a=acc_norm;
    vector<double> win_g=gyro_norm;

    double acc_var = variance(win_a);
    double gyro_var = variance(win_g);
    double t_axis = (start + 21+  win_size / 2.0) / fs;
    time_axis.push_back(t_axis);
    if(N<=520){
    // 累积方差和时间
    history_acc_var.push_back(acc_var);
    history_gyro_var.push_back(gyro_var);
   

    
        Th_acc = mean(history_acc_var) + 0.5*stddev(history_acc_var);  // 1.5倍标准差更宽松
        Th_gyro = mean(history_gyro_var) + 0.5*stddev(history_gyro_var);
    }
    else{
        // Th_acc = Th_acc;
        // Th_gyro = Th_gyro;
    }
    if(N<=520){
        bool is_motion = 0;
        history_ismotion.push_back(is_motion);

        // 5?? 识别原始运动段
        vector<int> diff_flag(history_ismotion.size() + 2, 0); // 前后补0
        for (size_t k = 1; k < diff_flag.size() - 1; ++k)
            diff_flag[k] = history_ismotion[k-1] ? 1 : 0;

        vector<int> raw_starts, raw_ends;
        for (size_t k = 1; k < diff_flag.size(); ++k) {
            int delta = diff_flag[k] - diff_flag[k-1];
            if (delta == 1) raw_starts.push_back(k-1);
            else if (delta == -1) raw_ends.push_back(k-2);
        }
        if (raw_ends.size() < raw_starts.size()) raw_ends.push_back(history_ismotion.size()-1);

    }
    else{
    // 4?? 阈值判断
    bool is_motion = (acc_var > Th_acc) || (gyro_var > Th_gyro);
    history_ismotion.push_back(is_motion);

    // 5?? 识别原始运动段
    vector<int> diff_flag(history_ismotion.size() + 2, 0); // 前后补0
    for (size_t k = 1; k < diff_flag.size() - 1; ++k)
        diff_flag[k] = history_ismotion[k-1] ? 1 : 0;

    vector<int> raw_starts, raw_ends;
    for (size_t k = 1; k < diff_flag.size(); ++k) {
        int delta = diff_flag[k] - diff_flag[k-1];
        if (delta == 1) raw_starts.push_back(k-1);
        else if (delta == -1) raw_ends.push_back(k-2);
    }
    if (raw_ends.size() < raw_starts.size()) raw_ends.push_back(history_ismotion.size()-1);

    // 6?? 合并相邻段
    for (size_t i = 0; i < raw_starts.size(); ++i) {
        double curr_start = time_axis[raw_starts[i]];
        double curr_end   = time_axis[raw_ends[i]];
        double merged_start = curr_start;
        double merged_end   = curr_end;

        size_t j = i + 1;
        while (j < raw_starts.size()) {
            double next_start = time_axis[raw_starts[j]];
            double next_end   = time_axis[raw_ends[j]];
            if ((next_start - merged_end) <= 2.0) {
                merged_end = max(merged_end, next_end);
                j++;
            } else break;
        }

        motion_segments.push_back({merged_start, merged_end, merged_end - merged_start});
        i = j - 1;
    }

    // 7?? 过滤短段
    if (!motion_segments.empty()) {
        vector<double> durations;
        for (auto &seg : motion_segments) durations.push_back(seg.duration);
        double median_dur = durations[durations.size()/2];
        double min_dur = max(0.2, 0.1 * median_dur);

        vector<Segment> confirmed;
        for (auto &seg : motion_segments)
            if (seg.duration >= min_dur) confirmed.push_back(seg);

        confirmed_segments = confirmed;
        return confirmed;
    }
}
    return {};
}



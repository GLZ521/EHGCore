#pragma once
#include <vector>
#include <iostream>
using namespace std;

struct Segment {
    double start_time;
    double end_time;
    double duration;
};
vector<vector<double>> readCSV(const string &filename) ;
class MotionDetector {
private:
    int fs;             // 采样率
    int win_size;       // 内部滑窗大小
    int step;           // 内部滑窗步长
    double Th_acc;      // 加速度阈值
    double Th_gyro;     // 角速度阈值

    // ==== 历史数据 ====
    int history_number ;
    
    // ==== 滑窗方差历史和时间轴 ====
    vector<double> history_acc_var;
    vector<double> history_gyro_var;
    vector<double> time_axis;

    // ==== 是否运动的历史标志 ====
    vector<int> history_ismotion;

    // ==== 已确认的运动段 ====
    vector<Segment> confirmed_segments;

public:
    // 构造函数
    MotionDetector(int fs, int win_size, int step);

    // 核心检测函数
    vector<Segment> detect(const vector<double> &ax,
                           const vector<double> &ay,
                           const vector<double> &az,
                           const vector<double> &gx,
                           const vector<double> &gy,
                           const vector<double> &gz);
};

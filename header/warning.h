#ifndef FETAL_HEART_RATE_ANALYSIS_H
#define FETAL_HEART_RATE_ANALYSIS_H

#include <vector>
#include <Eigen/Dense>

// 计算心率时使用的参数
const int RR_INTERVALS_COUNT = 12;   // 用于计算心率的RR间期数量
const int SKIP_INTERVALS = 1;        // 跳过的最小和最大值数量

// 警告标志枚举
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
};

// 减速类型枚举
enum DecelerationType {
    EARLY_DECELERATION = 0,    // 早期减速
    LATE_DECELERATION = 1,     // 晚期减速
    VARIABLE_DECELERATION = 2, // 变异减速
    PROLONGED_DECELERATION = 3,// 延长减速
    UNCLASSIFIED_DECELERATION = 4 // 未分类减速
};

// 函数声明
std::vector<int> warning_all_vector(double fs, const Eigen::MatrixXi& r_peaks_matrix,
                                   const Eigen::MatrixXi& r_peaks_matrix_m,
                                   const Eigen::MatrixXd& contraction_events,
                                   float M_max, float M_min, float f_max, float f_min);
std::vector<double> index_vector(double fs, const Eigen::MatrixXi& r_peaks_matrix,
                                const Eigen::MatrixXd& contraction_events,
                                const Eigen::MatrixXd& fmove_events);

#endif // FETAL_HEART_RATE_ANALYSIS_H
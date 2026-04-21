//
// Created by lidon on 2025/9/5.
//

#ifndef TEST_EIGEN_EXTRACT_ETOCO_H
#define TEST_EIGEN_EXTRACT_ETOCO_H


#include "Eigen/Dense"
using namespace Eigen;

struct SpatialAmpResult {
    std::vector<std::vector<double>> etoco_weighted; // [16 x T] 空间平滑+加权后的完整矩阵
    std::vector<double> amp_weight_out;              // [16 x 1] 各通道归一化权重
    std::vector<int> active_ch_idx;                  // [K x 1] 优质通道索引 (0-based)
};


void ExtractEtoco(const MatrixXf & ehg_signal, const int fs, MatrixXf &RmsCurve);

void PreprocessUC(const MatrixXf &ehg_raw, const int fs, MatrixXf & ehg_filt_final); 


/**
 * @brief 空间幅值一致性计算
 * * @param etoco_win      输入窗口矩阵 [n_channels x T]
 * @param spatial_kernel 空间平滑核 [n_channels x n_channels]
 * @param fs             采样率
 * @return SpatialAmpResult 结果结构体
 */
SpatialAmpResult SpatialAmplitudeConsist2(
    const std::vector<std::vector<double>>& etoco_win,
    const std::vector<std::vector<double>>& spatial_kernel,
    double fs);
#endif //TEST_EIGEN_EXTRACT_ETOCO_H

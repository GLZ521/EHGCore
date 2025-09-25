//
// Created by lidon on 2025/9/5.
//

#ifndef TEST_EIGEN_PREPROCESSUC_H
#define TEST_EIGEN_PREPROCESSUC_H
#include <Eigen/Dense>

// #include "filter.h"
#include "deque"
using namespace Eigen;
void preprocessUC(const MatrixXf &ehg_raw, const int fs, MatrixXf & ehg_filt_final);

#endif //TEST_EIGEN_PREPROCESSUC_H

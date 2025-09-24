//
// Created by lidon on 2025/9/5.
//

#ifndef TEST_EIGEN_EXTRACT_ETOCO_H
#define TEST_EIGEN_EXTRACT_ETOCO_H


#include "Eigen/Dense"
using namespace Eigen;
void extract_etoco(const MatrixXf & ehg_signal, const int fs, MatrixXf &RmsCurve);
#endif //TEST_EIGEN_EXTRACT_ETOCO_H

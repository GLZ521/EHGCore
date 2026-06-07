/**
 * @file FilterUtils.h
 * @brief Description
 * @author Jason Chen
 * @date 2026-04-21
 */

// #ifndef FILTERUTILS_H_
// #define FILTERUTILS_H_
// #pragma once

// #include <Eigen/Dense>

// using namespace Eigen;

// namespace FilterUtils {



// MatrixXf Medfilt1(MatrixXf x, int m)  ;
// MatrixXf FiltFilt(const MatrixXf &b,const MatrixXf &a,const MatrixXf &x) ;
// MatrixXf Filter1(const MatrixXf &b,const MatrixXf &a,const MatrixXf &x,const MatrixXf &z) ;

// /**
//  * @brief 差分方程实现 (Direct Form II Transposed), 支持状态传递
//  * @param bCoeffs 分子系数向量 (b)
//  * @param aCoeffs 分母系数向量 (a)
//  * @param inputSignal 输入信号段 (x)
//  * @param outputSignal 输出信号段 (y)
//  * @param filterState 滤波器状态 (zi)，必须在外部持久化以实现连续滤波
//  */
// void CustomOnlineFilter(const std::vector<float>& bCoeffs, 
//                         const std::vector<float>& aCoeffs, 
//                         const std::vector<float>& inputSignal, 
//                         std::vector<float>& outputSignal, 
//                         std::vector<float>& filterState);
// }

// #endif // FILTERUTILS_H_

#ifndef FILTER_UTILS_H
#define FILTER_UTILS_H

#include <Eigen/Dense>

using namespace Eigen;

namespace FilterUtils {



MatrixXf Medfilt1(MatrixXf x, int m)  ;
MatrixXf FiltFilt(const MatrixXf &b,const MatrixXf &a,const MatrixXf &x) ;

MatrixXf Filter1(const MatrixXf &b,const MatrixXf &a,const MatrixXf &x,const MatrixXf &z) ;

/**
 * @brief 差分方程实现 (Direct Form II Transposed), 支持状态传递
 * @param bCoeffs 分子系数向量 (b)
 * @param aCoeffs 分母系数向量 (a)
 * @param inputSignal 输入信号段 (x)
 * @param outputSignal 输出信号段 (y)
 * @param filterState 滤波器状态 (zi)，必须在外部持久化以实现连续滤波
 */
void CustomOnlineFilter(const std::vector<float>& bCoeffs, 
                        const std::vector<float>& aCoeffs, 
                        const std::vector<float>& inputSignal, 
                        std::vector<float>& outputSignal, 
                        std::vector<float>& filterState);
}

#endif // FILTERUTILS_H_
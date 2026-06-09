// //
// // Created by JasonChen on 2023/11/6.
// //

#ifndef ALGORITHM_FECGICAM_H
#define ALGORITHM_FECGICAM_H
#include <iostream>
#include "Eigen/Core"
#include "Eigen/Dense"
using namespace Eigen;
using namespace std;

// void Std_col(Ref<MatrixXf> A, VectorXf &OutputMatrix);
// MatrixXf FecgICAm( MatrixXf& X,int fs,int &offline_err);
// //MatrixXf FecgICAf(Ref<MatrixXf> X,int fs);
// void kurtFpDeIca(const MatrixXf X,Ref<MatrixXf> ica,int &cerr);
// void coshFpDeIca(const MatrixXf X,Ref<MatrixXf> ica,int &cerr);
// //void coshFpDeIcaf(const MatrixXf X,Ref<MatrixXf> ica,int &cerr);
// //void kurtFpDeIcaf(const MatrixXf X,Ref<MatrixXf> ica,int &cerr);




#include <Eigen/Dense>
#include <string>

using Eigen::MatrixXf;
using Eigen::Ref;

MatrixXf FecgICAm(MatrixXf& X, int fs, int& offline_err);

void coshFpDeIca(const MatrixXf X,
                 Ref<MatrixXf> ica,
                 int& cerr,
                 MatrixXf* W_columns_out = nullptr,
                 MatrixXf* W_transpose_out = nullptr,
                 MatrixXf* w_init_out = nullptr);

void kurtFpDeIca(const MatrixXf X,
                 Ref<MatrixXf> ica,
                 int& cerr,
                 MatrixXf* W_columns_out = nullptr,
                 MatrixXf* W_transpose_out = nullptr,
                 MatrixXf* w_init_out = nullptr);

// 兼容旧接口
void SetFpDeIcaDumpContextForDebug(const std::string& context);

// 新接口：同时设置 module 和 context
void SetFpDeIcaDumpScopeForDebug(const std::string& module,
                                 const std::string& context);

                                 #endif //ALGORITHM_FECGICAM_H
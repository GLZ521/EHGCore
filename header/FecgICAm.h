//
// Created by JasonChen on 2023/11/6.
//

#ifndef ALGORITHM_FECGICAM_H
#define ALGORITHM_FECGICAM_H
#include <iostream>
#include "Eigen/Core"
#include "Eigen/Dense"
using namespace Eigen;
using namespace std;

void Std_col(Ref<MatrixXf> A, VectorXf &OutputMatrix);
MatrixXf FecgICAm(Ref<MatrixXf> X,int fs,Ref<MatrixXf> Qm,Ref<MatrixXf> wm);
void FecgICAf(Ref<MatrixXf> X,int fs,Ref<MatrixXf> wf);
void kurtFpDeIca(const MatrixXf X,Ref<MatrixXf> ica,int &cerr,Ref<MatrixXf> Q,Ref<MatrixXf> w1);
void coshFpDeIca(const MatrixXf X,Ref<MatrixXf> ica,int &cerr,Ref<MatrixXf> Q,Ref<MatrixXf> w1);
void coshFpDeIcaf(const MatrixXf X,Ref<MatrixXf> ica,int &cerr,Ref<MatrixXf> w1);
void kurtFpDeIcaf(const MatrixXf X,Ref<MatrixXf> ica,int &cerr,Ref<MatrixXf> w1);
#endif //ALGORITHM_FECGICAM_H

#ifndef ALGORITHM_FECGICAF_H
#define ALGORITHM_FECGICAF_H

#include <iostream>
#include "Eigen/Core"
#include "Eigen/Dense"
#include "FecgICAm.h"

using namespace std;
using namespace Eigen;

void Std_col(Ref<MatrixXf> A, VectorXf &OutputMatrix);
MatrixXf FecgICAf(Ref<MatrixXf> Xe,int fs,Ref<MatrixXf> Qf,Ref<MatrixXf> wf);
void kurtFpDeIca1(const MatrixXf X,Ref<MatrixXf> ica,int &cerr,Ref<MatrixXf> Q,Ref<MatrixXf> w1);
void coshFpDeIca1(const MatrixXf X,Ref<MatrixXf> ica,int &cerr,Ref<MatrixXf> Q,Ref<MatrixXf> w1);

#endif //ALGORITHM_FECGICAF_H

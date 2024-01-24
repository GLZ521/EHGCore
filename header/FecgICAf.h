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
void kurtFpDeIca(const MatrixXf X,Ref<MatrixXf> ica,int &cerr);
void coshFpDeIca(const MatrixXf X,Ref<MatrixXf> ica,int &cerr);

#endif //ALGORITHM_FECGICAF_H

//
// Created by lidon on 2023/11/21.
//

#ifndef FILE_UTILS_CPP_PARM_OUT_H
#define FILE_UTILS_CPP_PARM_OUT_H
#include "Eigen/Dense"
#include "mean.h"
using namespace Eigen;

void parm_out(const MatrixXi &qrsM,const MatrixXi &qrsf,MatrixXi &RRm,MatrixXi &RRf,int &mhr,int &fhr);

#endif //FILE_UTILS_CPP_PARM_OUT_H

//
// Created by JasonChen on 2023/11/6.
//

#ifndef ALGORITHM_FECGDETRFILT_H
#define ALGORITHM_FECGDETRFILT_H
#include <iostream>
#include "mean.h"
#include "Eigen/Core"
#include "Eigen/Dense"
#include "sort.h"
#include "fliter.h"

using namespace std;
using namespace Eigen;
MatrixXf Medfilt1(MatrixXf x,int m);
MatrixXf medfilt1mit(MatrixXf x,int m,int nit) ;
MatrixXf  FecgDetrFilt(const MatrixXf &X,int fs);
#endif //ALGORITHM_FECGDETRFILT_H

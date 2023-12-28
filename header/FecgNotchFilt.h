//
// Created by JasonChen on 2023/11/6.
//

#ifndef ALGORITHM_FECGNOTCHFILT_H
#define ALGORITHM_FECGNOTCHFILT_H
#include <math.h>
#include "mean.h"
#include "fliter.h"
#include"Eigen/Dense"
#include "pwelch.h"
using namespace Eigen;
MatrixXf FecgNotchFilt(const MatrixXf &x,int fs,float &larger) ;
#endif //ALGORITHM_FECGNOTCHFILT_H

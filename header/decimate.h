//
// Created by lidon on 2023/12/11.
//

#ifndef ALGORITHM_DECIMATE_H
#define ALGORITHM_DECIMATE_H


#include <math.h>
#include "fliter.h"
#include"Eigen/Dense"

using namespace Eigen;
void decimate(const MatrixXf &x,int r,MatrixXf &y);
#endif //ALGORITHM_DECIMATE_H

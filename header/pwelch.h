//
// Created by JasonChen on 2023/11/6.
//

#ifndef ALGORITHM_PWELCH_H
#define ALGORITHM_PWELCH_H
#include "Eigen/Dense"
#include "fftw3.h"
#include "iostream"
#define Pi 3.141592653589793
using namespace std;
using namespace Eigen;

void pwelch(MatrixXf x,int fs ,Ref<MatrixXf> Px,Ref<MatrixXf> Fv) ;

#endif //ALGORITHM_PWELCH_H

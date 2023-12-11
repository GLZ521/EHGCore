//
// Created by JasonChen on 2023/11/6.
//

#ifndef ALGORITHM_INTERPFT_H
#define ALGORITHM_INTERPFT_H
#include <stdlib.h>
#include <complex>
#include <math.h>
#include <iostream>
#include "Eigen/Dense"
#include "fftw3.h"
#include "fliter.h"
using namespace Eigen;
using namespace std;

MatrixXf interpft(fftw_complex *x, int n,int N) ;
void interp(const MatrixXf &x,int r,MatrixXf &y);
#endif //ALGORITHM_INTERPFT_H

//
// Created by lidon on 2023/12/14.
//

#ifndef ALGORITHM_CFICA_H
#define ALGORITHM_CFICA_H


#include "Eigen/Dense"
#include "constant.h"
#include "findc.h"
#include "mean.h"
#include <stdio.h>
#include <stdlib.h>
#include <iostream>
#include "fftw3.h"
using namespace Eigen;
using namespace std;

void xcorr(const MatrixXf &x0,const MatrixXf &y0,MatrixXf &out,int option);
void cfica(const MatrixXf &x,const MatrixXf &refer,int fs,MatrixXf &wout,MatrixXf &yout);


#endif //ALGORITHM_CFICA_H

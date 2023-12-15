//
// Created by Administrator on 2023/9/24.
//

#ifndef SAMAT_C_FECGINTERP_H
#define SAMAT_C_FECGINTERP_H
#include "fftw3.h"
#include "Eigen/Dense"
#include <stdio.h>
#include <stdlib.h>
using namespace Eigen;
#include <math.h>
#include <iostream>
#include "fftw3.h"
#include "interpft.h"
//////////////��̬��ά���飬�������������д�С
using namespace Eigen;
using namespace std;


MatrixXf FecgInterp(MatrixXf x,int &fs, int inter1 );
#endif //SAMAT_C_FECGINTERP_H

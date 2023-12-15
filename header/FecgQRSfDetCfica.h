//
// Created by lidon on 2023/12/14.
//

#ifndef ALGORITHM_FECGQRSFDETCFICA_H
#define ALGORITHM_FECGQRSFDETCFICA_H


#include <iostream>
#include "Eigen/Core"
#include "Eigen/Dense"
#include "sort.h"
#include "mean.h"
#include "fftw3.h"
#include "fliter.h"
#include "FecgQRSfDet.h"
#include "decimate.h"
#include "FecgDetrFilt.h"
#include "interpft.h"
using namespace Eigen;
using namespace std;



MatrixXf FecgQRSfDetCfica(const MatrixXf &x0,int fs,const MatrixXf &qrsM);

#endif //ALGORITHM_FECGQRSFDETCFICA_H

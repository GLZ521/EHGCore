#ifndef ALGORITHM_FECGQRSMCANC_H
#define ALGORITHM_FECGQRSMCANC_H

#include <iostream>
#include <math.h>
#include "mean.h"
#include"Eigen/Dense"

using namespace Eigen;
using namespace std;

MatrixXf weightFun2(int npp,int npd,int fs);
MatrixXf FecgQRSmCanc(const MatrixXf &x,const MatrixXi &qrsM,int fs,MatrixXf &Se,int &offline_on);
MatrixXf FecgQRSfCanc(const MatrixXf &x,const MatrixXi &qrsM,int fs,MatrixXf &Se,int &offline_on);
#endif //ALGORITHM_FECGQRSMCANC_H

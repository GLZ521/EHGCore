#ifndef ALGORITHM_FECGQRSMDET_H
#define ALGORITHM_FECGQRSMDET_H

#include <iostream>
#include <math.h>
#include "mean.h"
#include "fliter.h"
#include"Eigen/Dense"

using namespace Eigen;
MatrixXi QRSdetectorM( Ref<MatrixXf> vadx,Ref< MatrixXf> vdx,int fs, float pth, float RRts,int pmQT );
MatrixXi FecgQRSmDet(const MatrixXf &se , int fs ,int &indexm);


#endif //ALGORITHM_FECGQRSMDET_H

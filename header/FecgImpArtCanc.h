//
// Created by JasonChen on 2023/11/6.
//

#ifndef ALGORITHM_FECGIMPARTCANC_H
#define ALGORITHM_FECGIMPARTCANC_H

#include "Eigen/Dense"
#include "stdio.h"
#include "mean.h"
#include "sort.h"
#include "FecgDetrFilt.h"
using namespace Eigen;
MatrixXf FecgImpArtCanc(MatrixXf x,int fs,int &offline_on);
#endif //ALGORITHM_FECGIMPARTCANC_H

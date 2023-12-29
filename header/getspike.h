//
// Created by lidon on 2023/12/20.
//

#ifndef ALGORITHM_GETSPIKE_H
#define ALGORITHM_GETSPIKE_H

#include "Eigen/Dense"
#include "mean.h"
#include "sort.h"
#include "decimate.h"
#include "interpft.h"
#include "FecgDetrFilt.h"
#include "findpeaks.h"
#include <cmath>
#include "structCell.h"
#include <stdlib.h>
cell getspike(Ref<MatrixXf> x,int fs ,int peakinterval);


#endif //ALGORITHM_GETSPIKE_H

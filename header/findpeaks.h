//
// Created by lidon on 2023/12/12.
//

#ifndef ALGORITHM_FINDPEAKS_H
#define ALGORITHM_FINDPEAKS_H

#include <cstdlib>
#include <stdio.h>
#include <numeric>
#include <iostream>
#include "constant.h"
#include "Eigen/Dense"
#include "mean.h"
#include "findc.h"
#include "sort.h"
using namespace Eigen;
using namespace std;
void findPeaks(const MatrixXf &y,float th,int peakInterval,MatrixXi &Loc);

#endif //ALGORITHM_FINDPEAKS_H

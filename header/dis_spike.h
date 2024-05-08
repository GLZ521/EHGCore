
#ifndef ALGORITHM_DIS_SPIKE_H
#define ALGORITHM_DIS_SPIKE_H

#include "Eigen/Dense"
#include "cfica.h"
using namespace Eigen;

void dis_spike(const MatrixXf &y,float p,MatrixXf & S,int offline_times);

#endif //ALGORITHM_DIS_SPIKE_H

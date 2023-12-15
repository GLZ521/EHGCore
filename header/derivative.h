#ifndef ALGORITHM_DERIVATIVE_H
#define ALGORITHM_DERIVATIVE_H

#include <iostream>
#include <math.h>
#include "fliter.h"
#include"Eigen/Dense"

using namespace Eigen;
using namespace std;

MatrixXf derivative(const MatrixXf &ecg,int fs);



#endif //ALGORITHM_DERIVATIVE_H

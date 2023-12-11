#ifndef TEST_FLITER_H
#define TEST_FLITER_H

#include <iostream>
#include <vector>
#include <cstdlib>
#include <ctime>
#include "Eigen/Dense"
#include "Eigen/Core"
#include <iostream>
#include "Eigen/Dense"
using namespace Eigen;
using namespace std;
using namespace Eigen;
MatrixXf filter(const MatrixXf &b,const MatrixXf &a,const MatrixXf &x,const MatrixXf &z ,MatrixXf &zf);
MatrixXf filter1(const MatrixXf &b,const MatrixXf &a,const MatrixXf &x,const MatrixXf &z);
MatrixXf filtfilt(const MatrixXf &b,const MatrixXf &a,const MatrixXf &x);


#endif //TEST_FLITER_H

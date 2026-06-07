#ifndef ALGORITHM_YANCHIBAIHUA3_H
#define ALGORITHM_YANCHIBAIHUA3_H

#include "Eigen/Dense"
#include "Eigen/LU"
#include <stdlib.h>
#include <stdio.h>
#include "Eigen/SVD"
#include <iostream>
#include "sort.h"


using namespace Eigen;
using namespace std;

void toeplitz(const Eigen::MatrixXf &c,const Eigen::MatrixXf &r,Ref<MatrixXf>y);
MatrixXf yanchibaihua3(const MatrixXf &x,int R,float po1,MatrixXf& Q,int& offline_err);
MatrixXf yanchibaihua(const MatrixXf &x,int R,const MatrixXf &Q , int& offline_on);
#endif //ALGORITHM_YANCHIBAIHUA3_H

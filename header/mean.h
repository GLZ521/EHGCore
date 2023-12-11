
#ifndef ALGORITHM_FECGICAF_H
#define ALGORITHM_FECGICAF_H
#include "Eigen/Dense"
#include <math.h>
#include <time.h>
#include "sort.h"

using namespace Eigen;
float min(float a, float b);
float max(float a, float b);
float sign(float a);
float Std1(const MatrixXf &x);
float median(const MatrixXf &x);
MatrixXf diff(const MatrixXf &a);
//MatrixXi diffi(const MatrixXi &a);
float meanMaxSc(Ref<MatrixXf> x,int nel,float percmi,float percma);
float meansc(const MatrixXf &x,int perci,int percf );
void mimaxsc(Ref<MatrixXf> x,int perci,int percf,float &mi,float &ma);
float maxsc(const MatrixXf& v,int perc);
void  meanMiMaSc(const MatrixXf &v,float nel,int percmi,int percma,float &xmeaMi,float &xmeaMa);

#endif //MAT_CPROGRAM_MEAN_H

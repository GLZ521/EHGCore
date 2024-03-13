#ifndef TEST_SORT_H
#define TEST_SORT_H
#include "Eigen/Dense"

using namespace Eigen;
int getpivot(Ref<MatrixXf> arr1,Ref<MatrixXi> arr2,int left, int right,int type);
void quicksort(Ref<MatrixXf> arr1,Ref<MatrixXi> arr2,int left, int right,int type);
void quicksort_num(float *arr1,int left, int right,int type);
#endif

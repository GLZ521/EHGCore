/**
 * @file SortUtils.h
 * @brief Description
 * @author Jason Chen
 * @date 2026-04-21
 */

#ifndef SORTUTILS_H_
#define SORTUTILS_H_
#pragma once
#include "Eigen/Dense"
using namespace Eigen;

namespace SortUtils {

void QuickSort(Ref<MatrixXf> arr1,Ref<MatrixXi> arr2,int left, int right,int type);
void QuickSortNum(float *arr1,int left, int right,int type);

}

#endif // SORTUTILS_H_
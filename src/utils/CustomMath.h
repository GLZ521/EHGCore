/**
 * @file CustomMath.h
 * @brief Description
 * @author Jason Chen
 * @date 2026-04-21
 */

#ifndef CUSTOMMATH_H_
#define CUSTOMMATH_H_
#pragma once
#include <cmath>
#include <algorithm>
#include <numeric>

namespace CustomMath {

double calc_mean(const std::vector<double>& v) ;

double calc_std(const std::vector<double>& v) ;

double calc_median(std::vector<double> v) ;

std::vector<double> calc_movmean(const std::vector<double>& v, int k) ;

double calc_pearson_corr(const std::vector<double>& x, const std::vector<double>& y) ;

}

#endif // CUSTOMMATH_H_
#ifndef DOWNSAMPLE_H
#define DOWNSAMPLE_H

#include <vector>
using namespace std;

/**
 * @brief 对二维向量进行降采样
 * 
 * @param table 原始二维数据（vector<vector<double>>）
 * @param factor 降采样因子，例如 4 表示每隔 4 行取一行
 * @return 降采样后的二维数据
 */
vector<vector<double>> downsample(const vector<vector<double>>& table, size_t factor);

#endif // DOWNSAMPLE_H

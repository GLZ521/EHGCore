#include "Downsample.h"

vector<vector<double>> downsample(const vector<vector<double>>& table, size_t factor) {
    vector<vector<double>> imu;
    if (factor == 0 || table.empty()) {
        return imu;  // 返回空结果以防除零或空输入
    }

    imu.reserve(table.size() / factor);
    for (size_t i = 0; i < table.size(); i += factor) {
        imu.push_back(table[i]);
    }

    return imu;
}

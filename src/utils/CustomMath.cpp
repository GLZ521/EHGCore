#include "CustomMath.h"

namespace CustomMath {


double calc_mean(const std::vector<double>& v) {
    if (v.empty()) return 0.0;
    double sum = std::accumulate(v.begin(), v.end(), 0.0);
    return sum / v.size();
}

double calc_std(const std::vector<double>& v) {
    if (v.size() <= 1) return 0.0;
    double m = calc_mean(v);
    double sum_sq = 0.0;
    for (double val : v) {
        sum_sq += (val - m) * (val - m);
    }
    return std::sqrt(sum_sq / (v.size() - 1)); // N-1 归一化
}

double calc_median(std::vector<double> v) { // 传值以进行原地排序
    if (v.empty()) return 0.0;
    std::sort(v.begin(), v.end());
    size_t n = v.size();
    if (n % 2 == 0) return (v[n / 2 - 1] + v[n / 2]) / 2.0;
    else return v[n / 2];
}

// 对应 MATLAB movmean (centered)
std::vector<double> calc_movmean(const std::vector<double>& v, int k) {
    int n = v.size();
    std::vector<double> res(n, 0.0);
    for (int i = 0; i < n; ++i) {
        int left = std::max(0, i - k / 2);
        int right = std::min(n - 1, i + (k - 1) / 2);
        double sum = 0.0;
        for (int j = left; j <= right; ++j) {
            sum += v[j];
        }
        res[i] = sum / (right - left + 1);
    }
    return res;
}

// 对应 MATLAB corr ('Rows', 'complete')
double calc_pearson_corr(const std::vector<double>& x, const std::vector<double>& y) {
    size_t n = x.size();
    if (n == 0 || n != y.size()) return 0.0;
    double mean_x = calc_mean(x);
    double mean_y = calc_mean(y);
    double num = 0.0, den_x = 0.0, den_y = 0.0;
    for (size_t i = 0; i < n; ++i) {
        double dx = x[i] - mean_x;
        double dy = y[i] - mean_y;
        num += dx * dy;
        den_x += dx * dx;
        den_y += dy * dy;
    }
    if (den_x == 0.0 || den_y == 0.0) return 0.0;
    return num / std::sqrt(den_x * den_y);
}
}
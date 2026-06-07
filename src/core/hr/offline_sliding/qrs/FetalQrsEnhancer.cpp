/**
 * @file FetalQrsEnhancer.cpp
 * @brief 低采样率QRS增强实现
 */

#include "core/hr/offline_sliding/qrs/FetalQrsEnhancer.h"
#include "core/hr/offline_sliding/NumericTypes.h"
#include "utils/FilterUtils.h"
#include "utils/CustomMath.h"

#include <Eigen/Dense>

#include <vector>
#include <cmath>
#include <algorithm>
#include <numeric>
#include <limits>
using OfflineSliding::Real;
using OfflineSliding::MatrixXr;

DEFAULT_NAMESPACE_BEGIN
namespace OfflineSliding {

// ============================================================
// Public: Enhance - 主入口
// ============================================================
Eigen::VectorXd FetalQrsEnhancer::Enhance(const Eigen::VectorXd& signal, int fs)
{
    if (signal.size() == 0) {
        return signal;
    }

    // Step 1: 中值去偏
    Eigen::VectorXd x = RemoveMedianBias(signal);

    // Step 2: 带通滤波 (8 ~ min(35, floor(0.45*fs)) Hz)
    int f_low = 8;
    int f_high = std::min(35, static_cast<int>(std::floor(0.45 * fs)));
    if (f_high <= f_low) {
        f_high = std::min(std::max(20, f_low + 4), static_cast<int>(std::floor(0.45 * fs)));
    }
    x = BandpassFilter(x, fs, f_low, f_high);

    // Step 3: 差分
    Eigen::VectorXd d = Differentiate(x);

    // Step 4: 平方
    Eigen::VectorXd e = Square(d);

    // Step 5: 短窗移动均值积分 (~40ms)
    int mwi_len = std::max(static_cast<int>(std::round(0.04 * fs)), 5);
    Eigen::VectorXd env = MovingWindowIntegrate(e, mwi_len);

    // Step 6: 归一化
    env = Normalize(env);

    return env;
}

// ============================================================
// Private: RemoveMedianBias
// ============================================================
Eigen::VectorXd FetalQrsEnhancer::RemoveMedianBias(const Eigen::VectorXd& x)
{
    // 计算中值
    std::vector<double> sorted(x.data(), x.data() + x.size());
    double med = CustomMath::calc_median(sorted);

    Eigen::VectorXd result = x.array() - med;
    return result;
}

// ============================================================
// Private: BandpassFilter
// ============================================================
Eigen::VectorXd FetalQrsEnhancer::BandpassFilter(const Eigen::VectorXd& x, int fs,
                                                  int f_low, int f_high)
{
    // 检查 Nyquist 条件: fs >= 2*(f_high+1)
    if (fs < 2 * (f_high + 1)) {
        return x;
    }

    // 使用 FilterUtils::FiltFilt (接口为 MatrixXf)
    // 需要构造 Butterworth 3阶带通滤波器系数
    // butter(3, [f1, f2]/(fs/2), 'bandpass') 产生 6阶(分子7系数, 分母7系数)
    double nyquist = fs / 2.0;
    double w_low = static_cast<double>(f_low) / nyquist;
    double w_high = static_cast<double>(f_high) / nyquist;

    // -------- Butterworth 3阶带通系数计算 --------
    // 预计算模拟原型极点, 然后双线性变换
    // 对于3阶Butterworth带通, 阶数=2*3=6, 共7个b/a系数
    const int order = 3;
    const int n_coeff = 2 * order + 1;  // 7

    // 模拟Butterworth极点 (3阶)
    std::vector<std::complex<double>> poles_s(order);
    for (int k = 0; k < order; ++k) {
        double theta = M_PI * (2.0 * (k + 1) + order - 1) / (2.0 * order);
        poles_s[k] = std::complex<double>(std::cos(theta), std::sin(theta));
    }

    // 频率预畸变
    double f1_warp = std::tan(M_PI * w_low / 1.0);   // tan(pi * Wn/2) but Wn already normalized
    double f2_warp = std::tan(M_PI * w_high / 1.0);
    // 修正: butter在MATLAB中使用 tan(pi*Wn/2)
    f1_warp = std::tan(M_PI * w_low * 0.5);
    f2_warp = std::tan(M_PI * w_high * 0.5);
    // 实际上对于 filtfilt, 直接用预存系数更可靠
    // 这里采用简化方案: 用FilterUtils::FiltFilt + 手动计算系数

    // 采用经典公式计算butterworth带通系数
    // 为简洁起见, 使用已验证的数值方法
    double bw = f2_warp - f1_warp;
    double w0 = f1_warp * f2_warp;  // center freq squared (geometric mean)
    double w0_sqrt = std::sqrt(w0);

    // 低通到带通变换: s -> (s^2 + w0) / (bw * s)
    // 带通极点 (2*order = 6 个)
    std::vector<std::complex<double>> poles_bp(2 * order);
    for (int k = 0; k < order; ++k) {
        std::complex<double> p = poles_s[k] * bw * 0.5;
        std::complex<double> disc = p * p - w0;
        std::complex<double> sq = std::sqrt(disc);
        poles_bp[2 * k] = p + sq;
        poles_bp[2 * k + 1] = p - sq;
    }

    // 双线性变换: s -> 2*(z-1)/(z+1), 极点映射
    std::vector<std::complex<double>> poles_z(2 * order);
    for (int i = 0; i < 2 * order; ++i) {
        poles_z[i] = (1.0 + poles_bp[i]) / (1.0 - poles_bp[i]);
    }

    // 零点: 带通3阶有 order 个零点在 z=1, order 个在 z=-1
    std::vector<std::complex<double>> zeros_z(2 * order);
    for (int i = 0; i < order; ++i) {
        zeros_z[i] = std::complex<double>(1.0, 0.0);
        zeros_z[i + order] = std::complex<double>(-1.0, 0.0);
    }

    // 从零极点构造多项式系数
    // b = poly(zeros), a = poly(poles)
    auto poly_from_roots = [](const std::vector<std::complex<double>>& roots) -> std::vector<double> {
        int n = static_cast<int>(roots.size());
        std::vector<std::complex<double>> coeffs(n + 1, std::complex<double>(0.0, 0.0));
        coeffs[0] = 1.0;
        for (int i = 0; i < n; ++i) {
            for (int j = i + 1; j >= 1; --j) {
                coeffs[j] = coeffs[j] - roots[i] * coeffs[j - 1];
            }
        }
        std::vector<double> float_coeffs(n + 1);
        for (int i = 0; i <= n; ++i) {
            float_coeffs[i] = coeffs[i].real();
        }
        return float_coeffs;
    };

    std::vector<double> b_coeffs = poly_from_roots(zeros_z);
    std::vector<double> a_coeffs = poly_from_roots(poles_z);

    // 增益归一化: 在带通中心频率处 |H(z)| = 1
    double w_center = (w_low + w_high) * 0.5 * M_PI;  // 数字频率
    std::complex<double> num(0.0, 0.0), den(0.0, 0.0);
    std::complex<double> ejw = std::exp(std::complex<double>(0.0, w_center));
    std::complex<double> z_eval = ejw;
    std::complex<double> z_pow(1.0, 0.0);
    for (int i = 0; i < n_coeff; ++i) {
        num += b_coeffs[i] * z_pow;
        den += a_coeffs[i] * z_pow;
        z_pow *= (1.0 / z_eval);  // z^(-i)
    }
    double gain = std::abs(den) / std::abs(num);

    for (auto& b : b_coeffs) {
        b *= gain;
    }

    // 归一化a[0] = 1
    double a0 = a_coeffs[0];
    for (auto& a : a_coeffs) { a /= a0; }
    for (auto& b : b_coeffs) { b /= a0; }

    // 转换为 MatrixXf 调用 FilterUtils::FiltFilt
    MatrixXr b_mat(1, n_coeff);
    MatrixXr a_mat(1, n_coeff);

    for (int i = 0; i < n_coeff; ++i) {
        b_mat(0, i) = static_cast<Real>(b_coeffs[i]);
        a_mat(0, i) = static_cast<Real>(a_coeffs[i]);
    }
    
    const int n_samples = static_cast<int>(x.size());
    MatrixXr x_mat(1, n_samples);
    for (int i = 0; i < n_samples; ++i) {
        x_mat(0, i) = static_cast<Real>(x(i));
    }

    MatrixXr y_mat = FilterUtils::FiltFilt(b_mat, a_mat, x_mat);

    Eigen::VectorXd result(n_samples);
    for (int i = 0; i < n_samples; ++i) {
        result(i) = static_cast<double>(y_mat(0, i));
    }

    return result;
}

// ============================================================
// Private: Differentiate
// ============================================================
Eigen::VectorXd FetalQrsEnhancer::Differentiate(const Eigen::VectorXd& x)
{
    int n = static_cast<int>(x.size());
    Eigen::VectorXd d(n);
    d(0) = 0.0;  // MATLAB: d = [0; diff(x)]
    for (int i = 1; i < n; ++i) {
        d(i) = x(i) - x(i - 1);
    }
    return d;
}

// ============================================================
// Private: Square
// ============================================================
Eigen::VectorXd FetalQrsEnhancer::Square(const Eigen::VectorXd& x)
{
    return x.array().square().matrix();
}

// ============================================================
// Private: MovingWindowIntegrate
// ============================================================
Eigen::VectorXd FetalQrsEnhancer::MovingWindowIntegrate(const Eigen::VectorXd& x, int win_len)
{
    int n = static_cast<int>(x.size());
    std::vector<double> vec(x.data(), x.data() + n);
    std::vector<double> result = CustomMath::calc_movmean(vec, win_len);

    Eigen::VectorXd out(n);
    for (int i = 0; i < n; ++i) {
        out(i) = result[i];
    }
    return out;
}

// ============================================================
// Private: Normalize
// ============================================================
Eigen::VectorXd FetalQrsEnhancer::Normalize(const Eigen::VectorXd& x)
{
    double mx = x.maxCoeff();
    if (std::isfinite(mx) && mx > std::numeric_limits<double>::epsilon()) {
        return x / mx;
    }
    return x;
}

} // namespace OfflineSliding
DEFAULT_NAMESPACE_END

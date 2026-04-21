#include "EtocoCore.h"
#include <cmath>
#include <algorithm>
#include "utils/FilterUtils.h"
#include "utils/CustomMath.h"


// 1. 对齐窗长
#define MEDFILT_UC_WIN 25 

const double EPS = 2.220446049250313e-16; // 对应 MATLAB 的 eps

// 辅助函数：去趋势 (线性回归去除偏移和斜率)
VectorXf Detrend(const VectorXf& x) {
    int n = x.size();
    if (n < 2) return x;
    VectorXf t = VectorXf::LinSpaced(n, 0, n - 1);
    
    // 线性回归求解 Ax = b -> [t, 1] * [slope, intercept]^T = x
    MatrixXf A(n, 2);
    A.col(0) = t;
    A.col(1) = VectorXf::Ones(n);
    Vector2f stats = A.colPivHouseholderQr().solve(x);
    
    return x - (A * stats);
}

void PreprocessUC(const MatrixXf &ehg_raw, const int fs, MatrixXf & ehg_filt_final) {
    // 假设输入 ehg_raw 为 [6000 x 16]
    int n_channels = ehg_raw.cols();
    int n_samples = ehg_raw.rows();
    ehg_filt_final.resize(n_samples, n_channels);
    if(n_channels==0||n_samples==0){
        ehg_filt_final.setZero();
        return;
    }
    if (fs <= 0) {
      ehg_filt_final = ehg_raw;
      return;
    }
    
    for (int i = 0; i < n_channels; i++) {
        // --- 步骤 1: 获取一列数据 (单通道) ---
        VectorXf sig = ehg_raw.col(i);

        // --- 步骤 2: 去趋势 (对齐 MATLAB detrend) ---
        sig = Detrend(sig);

        // --- 步骤 3: 中值滤波 (对齐 MATLAB 窗长 25) ---
        // 注意：这里的 Medfilt1 需要支持窗长参数
        MatrixXf sig_med = FilterUtils::Medfilt1(sig, MEDFILT_UC_WIN);

        // --- 步骤 4: 零相移滤波 (0.3-3Hz) ---
        Matrix<float,3,1> b1;
        Matrix<float,3,1> a1;
        b1 << 0.040709366864420f, 0.000000000000000f, -0.040709366864420f;
        a1 << 1.000000000000000f, -1.917728714403331f, 0.918581266271160f;
        
        // 确保你的 filtfilt 实现能处理 VectorXf 或 MatrixXf
        ehg_filt_final.col(i) = FilterUtils::FiltFilt(b1, a1, sig_med);
    }
}


/**
 * 严格对齐 MATLAB extract_etoco_1 逻辑
 * 接口保持不变：输入 [样本x通道] 矩阵，输出 [样本x通道] 结果
 */
void ExtractEtoco(const MatrixXf & ehg_signal, const int fs, MatrixXf &RmsCurve) {
    const int n_samples = ehg_signal.rows();
    const int n_channels = ehg_signal.cols();
    
    // ========== 1. 参数对齐 ==========
    // MATLAB: win_len = round(10 * fs), smooth_win = round(2 * fs)
    const int win_len = std::max(1, (int)std::round(10.0 * fs));
    const int smooth_win = std::max(1, (int)std::round(2.0 * fs));

    // 预分配结果空间并清零
    RmsCurve.setZero(n_samples, n_channels);

    // ========== 2. 核心处理循环 (逐通道) ==========
    for (int ch = 0; ch < n_channels; ++ch) {
        
        // --- 步骤 A: 信号平方 ---
        // 对应 MATLAB: sq_sig = ehg_signal .^ 2;
        VectorXf sq_sig = ehg_signal.col(ch).array().square();

        // --- 步骤 B: 10s 均方值计算 (模拟第一个 filter) ---
        // 对应 MATLAB: ms_curve = filter(ones(1, win_len)/win_len, 1, sq_sig);
        // 使用滑动窗口累加器实现 O(N) 复杂度的点对点计算，消灭阶梯感
        VectorXf ms_curve(n_samples);
        double running_sum_ms = 0.0;
        for (int i = 0; i < n_samples; ++i) {
            running_sum_ms += static_cast<double>(sq_sig(i));
            if (i >= win_len) {
                running_sum_ms -= static_cast<double>(sq_sig(i - win_len));
            }
            ms_curve(i) = static_cast<float>(running_sum_ms / win_len);
        }

        // --- 步骤 C: 开平方得到 RMS 曲线 ---
        // 对应 MATLAB: rms_curve = sqrt(ms_curve);
        VectorXf rms_vec = ms_curve.array().sqrt();

        // --- 步骤 D: 2s 增强型平滑 (模拟第二个 filter) ---
        // 对应 MATLAB: rms_curve = filter(ones(1, smooth_win)/smooth_win, 1, rms_curve);
        double running_sum_smooth = 0.0;
        for (int i = 0; i < n_samples; ++i) {
            running_sum_smooth += static_cast<double>(rms_vec(i));
            if (i >= smooth_win) {
                running_sum_smooth -= static_cast<double>(rms_vec(i - smooth_win));
            }
            // 写入最终矩阵
            RmsCurve(i, ch) = static_cast<float>(running_sum_smooth / smooth_win);
        }
    }
}


SpatialAmpResult SpatialAmplitudeConsist2(
    const std::vector<std::vector<double>>& etoco_win,
    const std::vector<std::vector<double>>& spatial_kernel,
    double fs) 
{
    SpatialAmpResult result;
    if (etoco_win.empty() || etoco_win[0].empty()) return result;

    // ════════════════════════════════════════════════════════════════════
    // 常量定义
    // ════════════════════════════════════════════════════════════════════
    const int MIN_ACTIVE_CH = 4;
    const int MAX_ACTIVE_CH = 8;
    const double QUALITY_THRESH = 0.1;
    const double DEAD_STD_RATIO = 0.05;
    const double OUTLIER_FACTOR = 5.0;
    const double HF_THRESH = 0.30;

    size_t n_channels = etoco_win.size();
    size_t T = etoco_win[0].size();

    // ════════════════════════════════════════════════════════════════════
    // 第一阶段：异常通道硬性筛查（三类判据）
    // ════════════════════════════════════════════════════════════════════
    std::vector<double> stds(n_channels);
    for (size_t i = 0; i < n_channels; ++i) {
        
        stds[i] = CustomMath::calc_std(etoco_win[i]);
    }

    // ── 判据1：死通道 / 近似直流
    double mean_std = CustomMath::calc_mean(stds);
    std::vector<bool> is_dead(n_channels);
    for (size_t i = 0; i < n_channels; ++i) is_dead[i] = (stds[i] < DEAD_STD_RATIO * mean_std);

    // ── 判据2：统计离群通道
    double median_std = CustomMath::calc_median(stds);
    std::vector<bool> is_outlier(n_channels);
    for (size_t i = 0; i < n_channels; ++i) is_outlier[i] = (stds[i] > OUTLIER_FACTOR * (median_std + EPS));

    // ── 判据3：高频噪声通道
    int win_len = std::max(static_cast<int>(std::round(0.5 * fs)), 3);
    std::vector<double> hf_scores(n_channels, 0.0);
    std::vector<bool> is_hf_noisy(n_channels, false);
    
    for (size_t ch = 0; ch < n_channels; ++ch) {
        std::vector<double> sig_smooth = CustomMath::calc_movmean(etoco_win[ch], win_len);
        std::vector<double> hf_comp(T);
        for (size_t t = 0; t < T; ++t) {
            hf_comp[t] = etoco_win[ch][t] - sig_smooth[t];
        }
        hf_scores[ch] = CustomMath::calc_std(hf_comp) / (stds[ch] + EPS);
        is_hf_noisy[ch] = (hf_scores[ch] > HF_THRESH);
    }

    // ── 汇总
    std::vector<bool> is_bad_ch(n_channels);
    std::vector<bool> valid_ch_mask(n_channels);
    bool any_valid = false;
    for (size_t i = 0; i < n_channels; ++i) {
        is_bad_ch[i] = is_dead[i] || is_outlier[i] || is_hf_noisy[i];
        valid_ch_mask[i] = !is_bad_ch[i];
        if (valid_ch_mask[i]) any_valid = true;
    }

    // ════════════════════════════════════════════════════════════════════
    // 第二阶段：构造稳健全局参考
    // ════════════════════════════════════════════════════════════════════
    std::vector<double> global_amp(T, 0.0);
    if (!any_valid) {
        std::fill(valid_ch_mask.begin(), valid_ch_mask.end(), true); // 回退到全通道
    }
    
    for (size_t t = 0; t < T; ++t) {
        std::vector<double> col_vals;
        for (size_t ch = 0; ch < n_channels; ++ch) {
            if (valid_ch_mask[ch]) col_vals.push_back(etoco_win[ch][t]);
        }
        global_amp[t] = CustomMath::calc_median(col_vals);
    }

    // ════════════════════════════════════════════════════════════════════
    // 第三阶段：幅值一致性评分
    // ════════════════════════════════════════════════════════════════════
    std::vector<double> valid_stds = stds;
    double max_s = 0.0;
    for (size_t i = 0; i < n_channels; ++i) {
        if (is_bad_ch[i]) valid_stds[i] = 0.0;
        if (valid_stds[i] > max_s) max_s = valid_stds[i];
    }
    max_s += EPS;

    std::vector<double> amp_consist(n_channels, 0.0);
    double sum_amp_consist = 0.0;
    for (size_t ch = 0; ch < n_channels; ++ch) {
        if (is_bad_ch[ch]) {
            amp_consist[ch] = 0.0;
            continue;
        }
        double r = CustomMath::calc_pearson_corr(etoco_win[ch], global_amp);
        if (stds[ch] < 0.1 * max_s) {
            amp_consist[ch] = 0.0;
        } else {
            amp_consist[ch] = std::max(0.0, r) * (stds[ch] / max_s) * (1.0 - hf_scores[ch]);
        }
        sum_amp_consist += amp_consist[ch];
    }

    // ════════════════════════════════════════════════════════════════════
    // 第四阶段：归一化权重
    // ════════════════════════════════════════════════════════════════════
    std::vector<double> amp_weight(n_channels, 0.0);
    if (sum_amp_consist == 0.0) {
        int valid_count = 0;
        for (bool v : valid_ch_mask) if (v) valid_count++;
        double w = 1.0 / std::max(valid_count, 1);
        for (size_t i = 0; i < n_channels; ++i) {
            if (valid_ch_mask[i]) amp_weight[i] = w;
        }
    } else {
        for (size_t i = 0; i < n_channels; ++i) {
            amp_weight[i] = amp_consist[i] / sum_amp_consist;
        }
    }
    result.amp_weight_out = amp_weight;

    // ════════════════════════════════════════════════════════════════════
    // 第五阶段：空间平滑 + 加权 (bsxfun @times)
    // ════════════════════════════════════════════════════════════════════
    result.etoco_weighted.assign(n_channels, std::vector<double>(T, 0.0));
    for (size_t i = 0; i < n_channels; ++i) {
        for (size_t t = 0; t < T; ++t) {
            double smoothed_val = 0.0;
            for (size_t k = 0; k < n_channels; ++k) { // spatial_kernel * etoco_win 矩阵乘法
                smoothed_val += spatial_kernel[i][k] * etoco_win[k][t];
            }
            result.etoco_weighted[i][t] = smoothed_val * amp_weight[i];
        }
    }

    // ════════════════════════════════════════════════════════════════════
    // 第六阶段：筛选优质通道
    // ════════════════════════════════════════════════════════════════════
    double max_amp = 0.0;
    for (double val : amp_consist) {
        if (val > max_amp) max_amp = val;
    }
    max_amp += EPS;

    std::vector<int>& active_idx = result.active_ch_idx;
    for (int i = 0; i < n_channels; ++i) {
        if (amp_consist[i] >= QUALITY_THRESH * max_amp) {
            active_idx.push_back(i);
        }
    }

    // 按得分降序排列
    auto sort_descend = [&amp_consist](int a, int b) {
        return amp_consist[a] > amp_consist[b];
    };
    std::sort(active_idx.begin(), active_idx.end(), sort_descend);

    // 保底
    if (active_idx.size() < MIN_ACTIVE_CH) {
        std::vector<int> sorted_idx(n_channels);
        std::iota(sorted_idx.begin(), sorted_idx.end(), 0); // 0, 1, 2...
        std::sort(sorted_idx.begin(), sorted_idx.end(), sort_descend);
        
        active_idx.clear();
        int limit = std::min(MIN_ACTIVE_CH, static_cast<int>(n_channels));
        for (int i = 0; i < limit; ++i) {
            active_idx.push_back(sorted_idx[i]);
        }
    }

    // 上限
    if (active_idx.size() > MAX_ACTIVE_CH) {
        active_idx.resize(MAX_ACTIVE_CH);
    }

    return result;
}
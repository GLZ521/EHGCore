#include "EtocoCore.h"
#include <cmath>
#include <algorithm>
#include <numeric>
#include "utils/FilterUtils.h"
#include "utils/CustomMath.h"


// 1. 对齐窗长
#define MEDFILT_UC_WIN 25 

const double EPS = 2.220446049250313e-16; // 对应 MATLAB 的 eps

// 辅助函数：去趋势 (线性回归去除偏移和斜率)
VectorXf Detrend(const VectorXf& x) {
    int nSamples = x.size();
    if (nSamples < 2) return x;
    VectorXf timeAxis = VectorXf::LinSpaced(nSamples, 0, nSamples - 1);
    
    // 线性回归求解 Ax = b -> [t, 1] * [slope, intercept]^T = x
    MatrixXf designMatrix(nSamples, 2);
    designMatrix.col(0) = timeAxis;
    designMatrix.col(1) = VectorXf::Ones(nSamples);
    Vector2f trendCoeff = designMatrix.colPivHouseholderQr().solve(x);
    
    return x - (designMatrix * trendCoeff);
}

void PreprocessUC(const MatrixXf &ehg_raw, const int fs, MatrixXf & ehg_filt_final) {
    // 假设输入 ehg_raw 为 [6000 x 16]
    int nChannels = ehg_raw.cols();
    int nSamples = ehg_raw.rows();
    ehg_filt_final.resize(nSamples, nChannels);
    if (nChannels == 0 || nSamples == 0) {
        ehg_filt_final.setZero();
        return;
    }
    if (fs <= 0) {
      ehg_filt_final = ehg_raw;
      return;
    }
    
    for (int i = 0; i < nChannels; i++) {
        // --- 步骤 1: 获取一列数据 (单通道) ---
        VectorXf sig = ehg_raw.col(i);

        // --- 步骤 2: 去趋势 (对齐 MATLAB detrend) ---
        sig = Detrend(sig);

        // --- 步骤 3: 中值滤波 (对齐 MATLAB 窗长 25) ---
        // 注意：这里的 Medfilt1 需要支持窗长参数
        MatrixXf sigMed = FilterUtils::Medfilt1(sig, MEDFILT_UC_WIN);

        // --- 步骤 4: 零相移滤波 (0.3-3Hz) ---
        Matrix<float,3,1> b1;
        Matrix<float,3,1> a1;
        b1 << 0.040709366864420f, 0.000000000000000f, -0.040709366864420f;
        a1 << 1.000000000000000f, -1.917728714403331f, 0.918581266271160f;
        
        // 确保你的 filtfilt 实现能处理 VectorXf 或 MatrixXf
        ehg_filt_final.col(i) = FilterUtils::FiltFilt(b1, a1, sigMed);
    }
}


/**
 * 严格对齐 MATLAB extract_etoco_1 逻辑
 * 接口保持不变：输入 [样本x通道] 矩阵，输出 [样本x通道] 结果
 */
void ExtractEtoco(const MatrixXf & ehg_signal, const int fs, MatrixXf &RmsCurve) {
    const int nSamples = ehg_signal.rows();
    const int nChannels = ehg_signal.cols();
    
    // ========== 1. 参数对齐 ==========
    // MATLAB: win_len = round(10 * fs), smooth_win = round(2 * fs)
    const int winLen = std::max(1, (int)std::round(10.0 * fs));
    const int smoothWin = std::max(1, (int)std::round(2.0 * fs));

    // 预分配结果空间并清零
    RmsCurve.setZero(nSamples, nChannels);

    // ========== 2. 核心处理循环 (逐通道) ==========
    for (int ch = 0; ch < nChannels; ++ch) {
        
        // --- 步骤 A: 信号平方 ---
        // 对应 MATLAB: sq_sig = ehg_signal .^ 2;
        VectorXf sqSig = ehg_signal.col(ch).array().square();

        // --- 步骤 B: 10s 均方值计算 (模拟第一个 filter) ---
        // 对应 MATLAB: ms_curve = filter(ones(1, win_len)/win_len, 1, sq_sig);
        // 使用滑动窗口累加器实现 O(N) 复杂度的点对点计算，消灭阶梯感
        VectorXf msCurve(nSamples);
        double runningSumMs = 0.0;
        for (int i = 0; i < nSamples; ++i) {
            runningSumMs += static_cast<double>(sqSig(i));
            if (i >= winLen) {
                runningSumMs -= static_cast<double>(sqSig(i - winLen));
            }
            msCurve(i) = static_cast<float>(runningSumMs / winLen);
        }

        // --- 步骤 C: 开平方得到 RMS 曲线 ---
        // 对应 MATLAB: rms_curve = sqrt(ms_curve);
        VectorXf rmsVec = msCurve.array().sqrt();

        // --- 步骤 D: 2s 增强型平滑 (模拟第二个 filter) ---
        // 对应 MATLAB: rms_curve = filter(ones(1, smooth_win)/smooth_win, 1, rms_curve);
        double runningSumSmooth = 0.0;
        for (int i = 0; i < nSamples; ++i) {
            runningSumSmooth += static_cast<double>(rmsVec(i));
            if (i >= smoothWin) {
                runningSumSmooth -= static_cast<double>(rmsVec(i - smoothWin));
            }
            // 写入最终矩阵
            RmsCurve(i, ch) = static_cast<float>(runningSumSmooth / smoothWin);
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

    size_t nChannels = etoco_win.size();
    size_t sampleCount = etoco_win[0].size();

    // ════════════════════════════════════════════════════════════════════
    // 第一阶段：异常通道硬性筛查（三类判据）
    // ════════════════════════════════════════════════════════════════════
    std::vector<double> stds(nChannels);
    for (size_t i = 0; i < nChannels; ++i) {
        
        stds[i] = CustomMath::calc_std(etoco_win[i]);
    }

    // ── 判据1：死通道 / 近似直流
    double meanStd = CustomMath::calc_mean(stds);
    std::vector<bool> isDead(nChannels);
    for (size_t i = 0; i < nChannels; ++i) isDead[i] = (stds[i] < DEAD_STD_RATIO * meanStd);

    // ── 判据2：统计离群通道
    double medianStd = CustomMath::calc_median(stds);
    std::vector<bool> isOutlier(nChannels);
    for (size_t i = 0; i < nChannels; ++i) isOutlier[i] = (stds[i] > OUTLIER_FACTOR * (medianStd + EPS));

    // ── 判据3：高频噪声通道
    int winLen = std::max(static_cast<int>(std::round(0.5 * fs)), 3);
    std::vector<double> hfScores(nChannels, 0.0);
    std::vector<bool> isHfNoisy(nChannels, false);
    
    for (size_t ch = 0; ch < nChannels; ++ch) {
        std::vector<double> sigSmooth = CustomMath::calc_movmean(etoco_win[ch], winLen);
        std::vector<double> hfComp(sampleCount);
        for (size_t t = 0; t < sampleCount; ++t) {
            hfComp[t] = etoco_win[ch][t] - sigSmooth[t];
        }
        hfScores[ch] = CustomMath::calc_std(hfComp) / (stds[ch] + EPS);
        isHfNoisy[ch] = (hfScores[ch] > HF_THRESH);
    }

    // ── 汇总
    std::vector<bool> isBadChannel(nChannels);
    std::vector<bool> validChannelMask(nChannels);
    bool anyValid = false;
    for (size_t i = 0; i < nChannels; ++i) {
        isBadChannel[i] = isDead[i] || isOutlier[i] || isHfNoisy[i];
        validChannelMask[i] = !isBadChannel[i];
        if (validChannelMask[i]) anyValid = true;
    }

    // ════════════════════════════════════════════════════════════════════
    // 第二阶段：构造稳健全局参考
    // ════════════════════════════════════════════════════════════════════
    std::vector<double> globalAmp(sampleCount, 0.0);
    if (!anyValid) {
        std::fill(validChannelMask.begin(), validChannelMask.end(), true); // 回退到全通道
    }
    
    for (size_t t = 0; t < sampleCount; ++t) {
        std::vector<double> colVals;
        for (size_t ch = 0; ch < nChannels; ++ch) {
            if (validChannelMask[ch]) colVals.push_back(etoco_win[ch][t]);
        }
        globalAmp[t] = CustomMath::calc_median(colVals);
    }

    // ════════════════════════════════════════════════════════════════════
    // 第三阶段：幅值一致性评分
    // ════════════════════════════════════════════════════════════════════
    std::vector<double> validStds = stds;
    double maxStd = 0.0;
    for (size_t i = 0; i < nChannels; ++i) {
        if (isBadChannel[i]) validStds[i] = 0.0;
        if (validStds[i] > maxStd) maxStd = validStds[i];
    }
    maxStd += EPS;

    std::vector<double> ampConsist(nChannels, 0.0);
    double sumAmpConsist = 0.0;
    for (size_t ch = 0; ch < nChannels; ++ch) {
        if (isBadChannel[ch]) {
            ampConsist[ch] = 0.0;
            continue;
        }
        double corr = CustomMath::calc_pearson_corr(etoco_win[ch], globalAmp);
        if (stds[ch] < 0.1 * maxStd) {
            ampConsist[ch] = 0.0;
        } else {
            ampConsist[ch] = std::max(0.0, corr) * (stds[ch] / maxStd) * (1.0 - hfScores[ch]);
        }
        sumAmpConsist += ampConsist[ch];
    }

    // ════════════════════════════════════════════════════════════════════
    // 第四阶段：归一化权重
    // ════════════════════════════════════════════════════════════════════
    std::vector<double> ampWeight(nChannels, 0.0);
    if (sumAmpConsist == 0.0) {
        int validCount = 0;
        for (bool isValid : validChannelMask) if (isValid) validCount++;
        double fallbackWeight = 1.0 / std::max(validCount, 1);
        for (size_t i = 0; i < nChannels; ++i) {
            if (validChannelMask[i]) ampWeight[i] = fallbackWeight;
        }
    } else {
        for (size_t i = 0; i < nChannels; ++i) {
            ampWeight[i] = ampConsist[i] / sumAmpConsist;
        }
    }
    result.amp_weight_out = ampWeight;

    // ════════════════════════════════════════════════════════════════════
    // 第五阶段：空间平滑 + 加权 (bsxfun @times)
    // ════════════════════════════════════════════════════════════════════
    result.etoco_weighted.assign(nChannels, std::vector<double>(sampleCount, 0.0));
    for (size_t i = 0; i < nChannels; ++i) {
        for (size_t t = 0; t < sampleCount; ++t) {
            double smoothedVal = 0.0;
            for (size_t k = 0; k < nChannels; ++k) { // spatial_kernel * etoco_win 矩阵乘法
                smoothedVal += spatial_kernel[i][k] * etoco_win[k][t];
            }
            result.etoco_weighted[i][t] = smoothedVal * ampWeight[i];
        }
    }

    // ════════════════════════════════════════════════════════════════════
    // 第六阶段：筛选优质通道
    // ════════════════════════════════════════════════════════════════════
    double maxAmp = 0.0;
    for (double val : ampConsist) {
        if (val > maxAmp) maxAmp = val;
    }
    maxAmp += EPS;

    std::vector<int>& activeIdx = result.active_ch_idx;
    for (int i = 0; i < static_cast<int>(nChannels); ++i) {
        if (ampConsist[i] >= QUALITY_THRESH * maxAmp) {
            activeIdx.push_back(i);
        }
    }

    // 按得分降序排列
    auto sortDescend = [&ampConsist](int a, int b) {
        return ampConsist[a] > ampConsist[b];
    };
    std::sort(activeIdx.begin(), activeIdx.end(), sortDescend);

    // 保底
    if (activeIdx.size() < MIN_ACTIVE_CH) {
        std::vector<int> sortedIdx(nChannels);
        std::iota(sortedIdx.begin(), sortedIdx.end(), 0); // 0, 1, 2...
        std::sort(sortedIdx.begin(), sortedIdx.end(), sortDescend);
        
        activeIdx.clear();
        int limit = std::min(MIN_ACTIVE_CH, static_cast<int>(nChannels));
        for (int i = 0; i < limit; ++i) {
            activeIdx.push_back(sortedIdx[i]);
        }
    }

    // 上限
    if (activeIdx.size() > MAX_ACTIVE_CH) {
        activeIdx.resize(MAX_ACTIVE_CH);
    }

    return result;
}
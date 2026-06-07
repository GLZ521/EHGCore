#include "EtocoCore.h"
#include <cmath>
#include <algorithm>
#include <numeric>
#include "core/config/EHGCoreConfig.h"
#include "core/etoco/ElectrodeCoords.h"
#include "utils/FilterUtils.h"
#include "utils/CustomMath.h"
#include "core/etoco/PcaFusionOptimized.h"
#include "core/common/logger.h"

namespace FlexMatrix::Earth::Core::Etoco{

EtocoCore& EtocoCore::GetInstance() {
    static EtocoCore instance;
    return instance;
}

void EtocoCore::PrecomputeSpatialKernel() {
    const int channelCount = EHGCoreConfig::GetInstance().GetChannelNumber();
    if (channelCount <= 0) {
        spatial_kernel_.resize(0, 0);
        return;
    }

    std::vector<float> xCm(static_cast<size_t>(channelCount));
    std::vector<float> yCm(static_cast<size_t>(channelCount));
    if (channelCount == ElectrodeConfig::TotalCount) {
        GetAllElectrodeCenters(xCm.data(), yCm.data());
    } else {
        spatial_kernel_ = Eigen::MatrixXf::Identity(channelCount, channelCount);
        return;
    }

    const float sigma = 2.0f;
    const float sigma2 = sigma * sigma;
    const float twoSigma2 = 2.0f * sigma2;

    spatial_kernel_.resize(channelCount, channelCount);
    for (int i = 0; i < channelCount; ++i) {
        float rowSum = 0.0f;
        for (int j = 0; j < channelCount; ++j) {
            const float dx = xCm[static_cast<size_t>(i)] - xCm[static_cast<size_t>(j)];
            const float dy = yCm[static_cast<size_t>(i)] - yCm[static_cast<size_t>(j)];
            const float dist2 = dx * dx + dy * dy;
            const float weight = std::exp(-dist2 / twoSigma2);
            spatial_kernel_(i, j) = weight;
            rowSum += weight;
        }

        if (rowSum > 0.0f) {
            spatial_kernel_.row(i) /= rowSum;
        } else {
            spatial_kernel_.row(i).setConstant(1.0f / static_cast<float>(channelCount));
        }
    }
}

const Eigen::MatrixXf& EtocoCore::GetSpatialKernel() {
    if (spatial_kernel_.size() == 0) {
        const int channelCount = EHGCoreConfig::GetInstance().GetChannelNumber();
        if (channelCount > 0) {
            spatial_kernel_ = Eigen::MatrixXf::Identity(channelCount, channelCount);
        }
    }
    return spatial_kernel_;
}

void EtocoCore::SetSpatialKernel(const Eigen::MatrixXf& kernel) {
    spatial_kernel_ = kernel;
}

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

int EtocoCore::GetETOCO(const Eigen::MatrixXf &signals,EHGFeature &feature)  
{
    MatrixXf ehgFiltFinal ;
    PreprocessUC(signals, EHGCoreConfig::GetInstance().GetSamlingFrequency(), ehgFiltFinal);
    MatrixXf RmsCurve ;
    // 16 通道各通道分别提取 eTOCO，RmsCurve 为 (n_samples, n_channels)
    ExtractEtoco(ehgFiltFinal, EHGCoreConfig::GetInstance().GetSamlingFrequency(), RmsCurve);
    // std::cout << RmsCurve(0, 0)<< std::endl;
    // std::cout << "Final PCA Out[last]: " << RmsCurve(0, 0) << std::endl;
    /*// 利用主循环外预计算的空间权重对多通道做一致性加权与空间处理
    {
        const Eigen::MatrixXf &kernel = GetSpatialKernel();
        if (kernel.rows() == RmsCurve.cols() && kernel.cols() == RmsCurve.cols()) {
            Eigen::MatrixXf etoco_weighted;
            spatial_amplitude_consist(RmsCurve, kernel, etoco_weighted);
            RmsCurve = std::move(etoco_weighted);
        }
    }*/
    // 声明三路输出变量（作用域覆盖到 PCA 调用）
    std::vector<double>              sac_amp_weight;   // [n_channels] 各通道权重
    std::vector<int>                 sac_active_idx;   // [K] 优质通道索引(0-based)
    std::vector<std::vector<double>> sac_etoco_weighted_vec; // [n_channels][n_samples]

    {
        const int n_ch  = static_cast<int>(RmsCurve.cols());
        const int n_smp = static_cast<int>(RmsCurve.rows());
        const Eigen::MatrixXf &kernel = GetSpatialKernel();

        // Step A: RmsCurve [n_smp, n_ch] → std::vector<vector<double>> [n_ch][n_smp]
        std::vector<std::vector<double>> etoco_in(
            static_cast<size_t>(n_ch),
            std::vector<double>(static_cast<size_t>(n_smp)));
        for (int ch = 0; ch < n_ch; ++ch)
            for (int t = 0; t < n_smp; ++t)
                etoco_in[static_cast<size_t>(ch)][static_cast<size_t>(t)] =
                    static_cast<double>(RmsCurve(t, ch));

        // Step B: kernel [n_ch, n_ch] → std::vector<vector<double>>
        std::vector<std::vector<double>> kernel_vec(
            static_cast<size_t>(n_ch),
            std::vector<double>(static_cast<size_t>(n_ch)));
        if (kernel.rows() == n_ch && kernel.cols() == n_ch) {
            for (int i = 0; i < n_ch; ++i)
                for (int j = 0; j < n_ch; ++j)
                    kernel_vec[static_cast<size_t>(i)][static_cast<size_t>(j)] =
                        static_cast<double>(kernel(i, j));
        } else {
            // 核维度不匹配时退化为单位阵（不做空间平滑）
            for (int i = 0; i < n_ch; ++i)
                kernel_vec[static_cast<size_t>(i)][static_cast<size_t>(i)] = 1.0;
        }

        // Step C: 调用 spatial_amplitude_consist_2，取全部三路输出
        const double fs_d = static_cast<double>(
            EHGCoreConfig::GetInstance().GetSamlingFrequency());
        SpatialAmpResult sac_result =
            SpatialAmplitudeConsist2(etoco_in, kernel_vec, fs_d);

        sac_amp_weight        = sac_result.amp_weight_out;  // [n_ch]
        sac_active_idx        = sac_result.active_ch_idx;   // [K]
        sac_etoco_weighted_vec = sac_result.etoco_weighted; // [n_ch][n_smp]

        // Step D: 将加权后结果写回 RmsCurve [n_smp, n_ch]
        for (int ch = 0; ch < n_ch; ++ch)
            for (int t = 0; t < n_smp; ++t)
                RmsCurve(t, ch) = static_cast<float>(
                    sac_etoco_weighted_vec[static_cast<size_t>(ch)]
                                         [static_cast<size_t>(t)]);

        // 兜底：若输出为空则填均等权重
        if (sac_amp_weight.empty()) {
            sac_amp_weight.assign(static_cast<size_t>(n_ch),
                                  1.0 / static_cast<double>(n_ch));
        }
        if (sac_active_idx.empty()) {
            sac_active_idx.resize(static_cast<size_t>(n_ch));
            std::iota(sac_active_idx.begin(), sac_active_idx.end(), 0);
        }
    }
#if 0
    //std::cout << "Final PCA Out[quanzhong]: " << RmsCurve(0, 0) << std::endl;
    {
        std::ofstream ofs_pre("/home/zlan/workspace/earth/EHGCore/data/pre_pca_16ch_1.txt", std::ios::app);
        if (ofs_pre) {
            // 我们只保存当前步长（最后 50 点）的中间值，避免重复保存窗口重叠部分
            int step = EHGCoreConfig::GetInstance().GetETOCOOnlineStep();
            int start = std::max(3000, 3000);
            for (int i = start; i < 3000+step; ++i) {
                for (int j = 0; j < RmsCurve.cols(); ++j) {
                    ofs_pre << RmsCurve(i, j) << (j == RmsCurve.cols() - 1 ? "" : ",");
                }
                ofs_pre << "\n";
            }
            //  std::cout << "Final PCA Out[last]: " << RmsCurve(0, 0) << std::endl;
        }
    }
#endif
    
    /*std::vector<float> fused_amp;
    if (RmsCurve.rows() > 0 && RmsCurve.cols() > 0) {
        // PCA 算法期望的输入维度是 [通道数, 采样点数]，即 [n_ch, n_samples]
        // 因此需要对 [n_samples, n_channels] 的 RmsCurve 进行转置
        Eigen::MatrixXf RmsCurve_T = RmsCurve.transpose();
        pca_fusion_strict(RmsCurve_T, fused_amp);
    }*/
     // 静态实例和计数器（跨帧持久化，对应 MATLAB persistent）
    static PcaFusionOptimized pca_processor;
    static int pca_update_counter  = 0;
    const  int update_interval     = 10;   // 对应 MATLAB update_interval = 10
    const  int max_counter_limit   = 1000; // 对应 MATLAB if counter>=1000, reset

    std::vector<float> fused_amp;

    if (RmsCurve.rows() > 0 && RmsCurve.cols() > 0 &&
        !sac_etoco_weighted_vec.empty()) {

        // 对应 MATLAB: pca_update_counter = pca_update_counter + 1;
        pca_update_counter++;

        // 对应 MATLAB: update_now = (mod(pca_update_counter, update_interval) == 1);
        bool should_update = (pca_update_counter % update_interval == 1);

        // 对应 MATLAB: if pca_update_counter >= 1000, pca_update_counter = 0; end
        if (pca_update_counter >= max_counter_limit) {
            pca_update_counter = 0;
        }

        // 调用 PCAFusionOptimized::process（对应 pca_fusion_200HZ）
        // 输入：sac_etoco_weighted_vec [n_ch][n_smp] (double vector，与接口匹配)
        //       should_update          bool
        //       sac_amp_weight         [n_ch] double vector
        //       sac_active_idx         [K]    int vector
        std::vector<double> fused_amp_d =
            pca_processor.ProcessData(sac_etoco_weighted_vec,
                                  should_update,
                                  sac_amp_weight,
                                  sac_active_idx);

        if (fused_amp_d.empty()) {
            LOGGER_DEBUG("PCA process 返回空向量，本帧跳过");
            feature.SetETOCOStrength(0.0f);
            return 0;
        }

        // double → float 转换
        fused_amp.resize(fused_amp_d.size());
        for (size_t i = 0; i < fused_amp_d.size(); ++i)
            fused_amp[i] = static_cast<float>(fused_amp_d[i]);
    }
    //std::cout << "Final PCA Out[pca]: " << fused_amp.back() << std::endl;
    // --- 【PCA 之后】：保存融合后的单通道数据 ---
#if 0
    {
        std::ofstream ofs_post("/home/zlan/workspace/earth/EHGCore/data/post_pca_fused_1.txt", std::ios::app);
        if (ofs_post) {
            int step = EHGCoreConfig::GetInstance().GetETOCOOnlineStep();
            int start = fused_amp.size() - step;
            for (size_t i = start; i < fused_amp.size(); ++i) {
                ofs_post << fused_amp[i] << "\n";
                // std::cout << "Final PCA Out[last]: " << fused_amp[i] << std::endl;
            }
            if (!fused_amp.empty()) {
            
        }
        }
    }
#endif
    
    /*const int step = EHGCoreConfig::GetInstance().GetETOCOOnlineStep();
    const int total_rows = fused_amp.size(); // 如果 PCA 函数失败，这里是 0
    const int start_row = total_rows - step; // 0 - 50 = -50
    const int actual_len = step;*/
    const int step       = EHGCoreConfig::GetInstance().GetETOCOOnlineStep();
    const int total_rows = static_cast<int>(fused_amp.size());
    // std::max(0, ...) 保护：fused_amp 不足 step 长时从头取，不会负数越界
    const int win_center = 3000;  // win_size/2
    const int start_row  = win_center; 
    const int actual_len = step ;// 实际可取长度，≤ step

    std::vector<float> etoco;
    etoco.reserve(static_cast<size_t>(std::max(0, step)));
    for (int i = win_center; i < win_center + step; i++) {
        etoco.push_back(fused_amp[static_cast<size_t>(i)]);
        // std::cout << "Final PCA Out[fus]: " << fused_amp[static_cast<size_t>(i)] << std::endl;
    }
    // std::cout << "Final PCA Out[last]: " << etoco.back() << std::endl;

    // ... 前面的 PCA 融合代码保持不变 ...
    if (!etoco.empty()) {
        // 填入你提供的系数 (使用 float 精度)
        static const std::vector<float> B_COEFF = {
            9.86522107443758e-08f, 1.97304421488752e-07f, 9.86522107443758e-08f
        };
        static const std::vector<float> A_COEFF = {
            1.0f, -1.99911142347080f, 0.999111818079639f
        };
    
        // 关键：zi_state 必须是 static，才能记录历史状态实现“在线滤波”
        static std::vector<float> zi_state; 
        
        std::vector<float> filtered_output;
        FilterUtils::CustomOnlineFilter(B_COEFF, A_COEFF, etoco, filtered_output, zi_state);
        // 【增益补偿】对应 MATLAB: (latest_fused_smooth / gain_loss) * 100
        // 根据当前设备链路，增益补偿使用 1.0f。
        const float gain_loss = 1.0f;
        for (float &val : filtered_output) {
            val = val / gain_loss;
            if (val < 0.0f) {
                val = 0.0f;
            }
        }
        etoco = std::move(filtered_output);
    }

    // 【核心改进】：直接调用打包好的宫缩检测逻辑
    // etoco 是经过 PCA 和滤波后的信号段
    // const int step = EHGCoreConfig::GetInstance().GetETOCOOnlineStep();
    const int fs = EHGCoreConfig::GetInstance().GetSamlingFrequency();
    
    this->ucDetector_.Process(etoco, step, fs, feature);

    // 统一使用 UcDetector 输出作为最终曲线并做前端保护截断。
    std::vector<float> final_etoco = feature.GetETOCOSignal();
    if (final_etoco.empty()) {
        final_etoco = etoco;
    }
    for (float &v : final_etoco) {
        if (v < 0.0f) {
            v = 0.0f;
        }
        if (v > 89.0f) {
            v = 89.0f;
        }
    }
    feature.SetETOCOSignal(final_etoco);
//     // ... 后续的宫缩检测逻辑保持不变 ...
//     feature.SetETOCOSignal(etoco);
//     if (etoco.empty() || step <= 0) {
//         feature.SetETOCOStrength(0.0f);
//         feature.SetEHGSignal({});
//         return 0;
//     }
    
//     //====================
//     // 宫缩检测逻辑 (对应MATLAB状态机)
//     //====================
//     static int   total_samples_processed = 0;
//     static bool  learning_done           = false;
//     static float baseline                = 0.0f;
//     static float sigma                   = 1.0f;
//     static std::vector<float> warmup_buffer;
    
//     static const float alpha_slow        = 0.0005f;
//     static const float sigma_update_rate = 0.001f;
    
//     static int   uc_state                = 0;
//     static float cont_start_time         = 0.0f;
//     static float current_uc_peak         = 0.0f;

//     const float GLOBAL_SKIP_SEC   = 90.0f;
//     const float WARMUP_PERIOD_SEC = 300.0f;
//     const float min_uc_duration   = 30.0f;
//     const float max_uc_duration   = 120.0f;
//     int fs = EHGCoreConfig::GetInstance().GetSamlingFrequency();

//     // 更新时间流
//     total_samples_processed += step;
//     float current_sim_time = static_cast<float>(total_samples_processed) / fs;

//     // 1. 静默期控制 (输出0)
//     if (current_sim_time < GLOBAL_SKIP_SEC) {
//         std::vector<float> zero_etoco(step, 0.0f);
//         feature.SetETOCOSignal(zero_etoco);
//         feature.SetETOCOStrength(0.0f);
//         goto activation_imaging; // 跳过后续所有计算
//     }
// {
//     float effective_time = current_sim_time - GLOBAL_SKIP_SEC;

//     // 2. 基线追踪与切换逻辑
//     if (effective_time <= WARMUP_PERIOD_SEC) {
//         // --- 【学习期】：动态生长中值 ---
//         warmup_buffer.insert(warmup_buffer.end(), etoco.begin(), etoco.end());
//         baseline = median_copy(warmup_buffer);
//         sigma    = calculate_mad(warmup_buffer, baseline);
//     } else {
//         // --- 【切换与稳定期】 ---
//         if (!learning_done) {
//             // 临界点只执行一次：锁定全局基线并释放内存
//             baseline = median_copy(warmup_buffer);
//             sigma    = calculate_mad(warmup_buffer, baseline);
            
//             std::vector<float>().swap(warmup_buffer); // 彻底释放内存
//             learning_done = true;
//             LOGGER_INFO("学习期结束，锁定全局基线: {:.2f}, sigma: {:.2f}", baseline, sigma);
//         } else {
//             // 稳定期：EMA 极慢更新
//             float current_mean = 0.0f;
//             for (float v : etoco) current_mean += v;
//             current_mean /= etoco.size();

//             baseline = (1.0f - alpha_slow) * baseline + alpha_slow * current_mean;
//             sigma    = (1.0f - sigma_update_rate) * sigma + sigma_update_rate * std::fabs(current_mean - baseline);
//         }
//     }

//     // 3. 尺度映射与非线性切除 (核心缺失补全)
//     float current_scale_factor = 100.0f / std::max(100.0f - baseline, 1.0f);
//     float mean_output = 0.0f;
    
//     for (size_t i = 0; i < etoco.size(); ++i) {
//         float val = (etoco[i] - baseline) * current_scale_factor;
//         if (val < 0.0f) val = 0.0f; // 滤除负值
//         etoco[i] = val;
//         mean_output += val;
//     }
//     mean_output /= etoco.size();

//     // 4. 宫缩状态机
//     float scaled_sigma = sigma; // 注意：MATLAB中直接使用了 sigma
//     float thres_enter  = 0.8f * scaled_sigma;
//     float thres_exit   = 0.6f * scaled_sigma;

//     if (uc_state == 0) {
//         if (mean_output > thres_enter) {
//             uc_state = 1;
//             cont_start_time = current_sim_time;
//             current_uc_peak = mean_output;
//         }
//     } else {
//         float dur = current_sim_time - cont_start_time;
//         current_uc_peak = std::max(current_uc_peak, mean_output);
//         float exit_gate = std::max(thres_exit, current_uc_peak * 0.3f);

//         if (dur > max_uc_duration) {
//             uc_state = 0; // 超时强制复位
//         } else if (mean_output < exit_gate) {
//             if (dur >= min_uc_duration) {
//                 // 生成宫缩事件
//                 UCEvent evt;
//                 evt.startTime = cont_start_time;
//                 evt.endTime   = current_sim_time;
//                 evt.duration  = dur;
//                 feature.AddUCEvent(evt);
                
//                 std::string phase_str = learning_done ? "稳定期" : "学习期";
//                 LOGGER_DEBUG("宫缩检出 [{}] {:.1f}s ~ {:.1f}s (持续: {:.0f}s)", phase_str, cont_start_time, current_sim_time, dur);
//             }
//             uc_state = 0;
//         }
//     }
//     if (current_sim_time > 400.0f && current_sim_time < 401.0f) {
//     printf("T:%.2f | Base:%.4f | Sig:%.4f | Val:%.4f | State:%d\n", 
//             current_sim_time, baseline, sigma, mean_output, uc_state);
// }

//     feature.SetInContraction(uc_state == 1);
//     feature.SetETOCOSignal(etoco); // 将缩放后的 0-100 平滑贴地信号推给前端显示
// }
    activation_imaging:
    //=========================================
    // 激活成像 (Activation Imaging) 计算逻辑
    //=========================================
    this->activation_imager_.UpdateImage(ehgFiltFinal, fs, GetSpatialKernel(), feature);

    //========================================================
    // 8. 数据输出与 10秒平均强度更新
    //========================================================
     // output_packet 即缩放归一化后的 etoco，此时 etoco 已完成基线减除和尺度映射
     float current_etoco_val = 0.0f;
     if (!final_etoco.empty()) {
         for (float v : final_etoco) current_etoco_val += v;
         current_etoco_val /= static_cast<float>(final_etoco.size());
     }
 
    static int strength_time = 0;
    static float strength_acc = 0.0f;
    strength_time += step;

    if(strength_time < 10 * fs) {
        strength_acc += current_etoco_val * step; 
    } else {
        float final_strength = (strength_time == 0) ? 0.0f : (strength_acc / static_cast<float>(strength_time));
        feature.SetETOCOStrength(final_strength);
        
        strength_acc = 0.0f;
        strength_time = 0;
    }

    // 滤波后的数据输出
    std::vector<float> filt_signal;
    filt_signal.reserve(static_cast<size_t>(actual_len));
    for (int i = win_center; i < win_center + step; i++) {
        filt_signal.push_back(ehgFiltFinal(i, 0));
    }
    // LOGGER_DEBUG("filt_signal size: {}",filt_signal.size()) ;
    feature.SetEHGSignal(final_etoco);
    // std::cout << "ehgFiltFinal: " << ehgFiltFinal.rows() << " x " << ehgFiltFinal.cols() << std::endl;
    // // std::cout << "filt_signal size: " << filt_signal.size() << std::endl;
    // // std::cout << "start_row: " << start_row << " total_rows: " << total_rows << std::endl;
    // feature.SetFilteredSignal(filt_signal); 

    //
    // static std::ofstream ofs("etoco_output.txt", std::ios::app); // 追加模式
    // for (float v : etoco) {
    //     ofs << v << "\n";   // 每个值单独一�?
    // }
    // ofs.flush();
    // char cwd[PATH_MAX];
    // if (getcwd(cwd, sizeof(cwd)) != nullptr) {
    //     std::cout << "Current working dir: " << cwd << std::endl;
    // }
    return 0 ;
}

int GetETOCO(const Eigen::MatrixXf &signals, EHGFeature &feature) {
    return EtocoCore::GetInstance().GetETOCO(signals, feature);
}

}
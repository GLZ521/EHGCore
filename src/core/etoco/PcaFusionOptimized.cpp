#include "PcaFusionOptimized.h"
#include <cmath>
#include <algorithm>
#include <numeric>
#include <set>

namespace FlexMatrix::Earth::Core {

PcaFusionOptimized::PcaFusionOptimized() {}

std::vector<double> PcaFusionOptimized::ProcessData(
    const std::vector<std::vector<double>>& etocoWeighted,
    bool updateFlag,
    const std::vector<double>& ampWeight,
    const std::vector<int>& activeChIdx) 
{
    // 防爆：基础输入检查
    if (etocoWeighted.empty() || etocoWeighted[0].empty()) return {};
    
    const size_t nTotalCh = etocoWeighted.size();
    const size_t nSamples = etocoWeighted[0].size();

    // 1. 通道突变检查 (使用 Jaccard 指数判断是否强制更新)
    bool forceByChange = false;
    if (!storedActiveIdx.empty()) {
        std::set<int> oldSet(storedActiveIdx.begin(), storedActiveIdx.end());
        std::set<int> newSet(activeChIdx.begin(), activeChIdx.end());
        
        int commonCount = 0;
        for(int idx : oldSet) if(newSet.count(idx)) commonCount++;
        
        size_t unionSize = oldSet.size() + newSet.size() - commonCount;
        if (unionSize > 0 && (static_cast<double>(commonCount) / unionSize) < PcaConfig::JaccardUpdateThreshold) {
            forceByChange = true;
        }
    }

    bool doUpdate = storedPrincipalVector.empty() || updateFlag || forceByChange;
    std::vector<double> firstPc(nSamples);
    std::vector<int> lockedIdx;
    std::vector<double> currentStd;
    std::vector<std::vector<double>> xNormalized; // [T x K]

    if (doUpdate) {
        lockedIdx = activeChIdx;
        NormalizationResult norm = NormalizeActiveChannels(etocoWeighted, lockedIdx);
        currentStd = norm.stdDevs;
        xNormalized = norm.normalizedData;

        std::vector<double> score;
        ComputeFirstPrincipalComponent(xNormalized, storedPrincipalVector, score, storedMeanVector);
        
        storedActiveIdx = lockedIdx;
        storedStdDev = currentStd;
        firstPc = score;
    } else {
        lockedIdx = storedActiveIdx;
        currentStd = storedStdDev;
        NormalizationResult norm = NormalizeActiveChannels(etocoWeighted, lockedIdx);
        xNormalized = norm.normalizedData;

        // 投影：score = (X - mu) * V
        for (size_t t = 0; t < nSamples; ++t) {
            double sum = 0;
            for (size_t k = 0; k < lockedIdx.size(); ++k) {
                sum += (xNormalized[t][k] - storedMeanVector[k]) * storedPrincipalVector[k];
            }
            firstPc[t] = sum;
        }
    }

    // 2. 符号校正：确保与平均趋势正相关
    double dotProduct = 0;
    for(size_t t = 0; t < nSamples; ++t) {
        double rowSum = 0;
        for(size_t k = 0; k < lockedIdx.size(); ++k) rowSum += xNormalized[t][k];
        dotProduct += firstPc[t] * rowSum;
    }
    if (dotProduct < 0) {
        for(double &val : firstPc) val = -val;
    }

    // 3. 幅值还原计算
    double maxS = *std::max_element(currentStd.begin(), currentStd.end());
    double sThreshold = maxS * PcaConfig::MaxStdThresholdRatio;
    
    std::vector<double> vActive(lockedIdx.size(), 0.0);
    int activeCount = 0;
    for(size_t i = 0; i < lockedIdx.size(); ++i) {
        if (currentStd[i] > sThreshold) {
            vActive[i] = storedPrincipalVector[i] * currentStd[i];
            activeCount++;
        }
    }
    activeCount = std::max(activeCount, 1);
    
    double vSqSum = std::accumulate(vActive.begin(), vActive.end(), 0.0, [](double a, double b){ return a + b * b; });
    double physicalScale = (std::sqrt(vSqSum) / std::sqrt(activeCount)) * activeCount;
    
    if (physicalScale < PcaConfig::NoiseThreshold) return std::vector<double>(nSamples, 0.0);

    // 4. 比例补偿与后处理
    double scaleFactor = static_cast<double>(nTotalCh) / std::max(static_cast<int>(activeChIdx.size()), 1);
    std::vector<double> rawOutput(nSamples);
    for(size_t t = 0; t < nSamples; ++t) {
        rawOutput[t] = firstPc[t] * physicalScale * scaleFactor;
    }

    // 基准扣除
    std::vector<double> sortedRaw = rawOutput;
    std::sort(sortedRaw.begin(), sortedRaw.end());
    double baseLevel = sortedRaw[nSamples / 10]; // 10th percentile

    // 5. 软阈值抑制近零噪声
    std::vector<double> fusedOutput(nSamples);
    for(size_t t = 0; t < nSamples; ++t) {
        double val = std::max(0.0, rawOutput[t] - baseLevel);
        // val * (1 - exp(-(val/k)^4))
        fusedOutput[t] = val * (1.0 - std::exp(-std::pow(val / PcaConfig::SoftThresholdK, PcaConfig::SoftThresholdPower)));
    }

    return fusedOutput;
}

PcaFusionOptimized::NormalizationResult PcaFusionOptimized::NormalizeActiveChannels(
    const std::vector<std::vector<double>>& etocoWeighted,
    const std::vector<int>& lockedIdx) 
{
    NormalizationResult res;
    size_t kNum = lockedIdx.size();
    size_t tNum = etocoWeighted[0].size();
    res.stdDevs.assign(kNum, 0.0);
    res.normalizedData.assign(tNum, std::vector<double>(kNum, 0.0));

    if (tNum <= 1) return res;

    for (size_t i = 0; i < kNum; ++i) {
        const auto& row = etocoWeighted[lockedIdx[i]];
        double mean = std::accumulate(row.begin(), row.end(), 0.0) / tNum;
        double sqDiffSum = 0;
        for(double v : row) sqDiffSum += (v - mean) * (v - mean);
        double s = std::sqrt(sqDiffSum / (tNum - 1));
        
        res.stdDevs[i] = s;
        if (s >= PcaConfig::NoiseThreshold) {
            for (size_t t = 0; t < tNum; ++t) {
                res.normalizedData[t][i] = (row[t] - mean) / s;
            }
        }
    }
    return res;
}

void PcaFusionOptimized::ComputeFirstPrincipalComponent(
    const std::vector<std::vector<double>>& normalizedData, 
    std::vector<double>& coeff, 
    std::vector<double>& score,
    std::vector<double>& meanVec) 
{
    size_t tNum = normalizedData.size();
    size_t kNum = normalizedData[0].size();
    if (tNum <= 1) return;

    meanVec.assign(kNum, 0.0);
    for(size_t j = 0; j < kNum; ++j) {
        for(size_t i = 0; i < tNum; ++i) meanVec[j] += normalizedData[i][j];
        meanVec[j] /= tNum;
    }

    // 协方差矩阵 (K x K)
    std::vector<std::vector<double>> cov(kNum, std::vector<double>(kNum, 0.0));
    for(size_t i = 0; i < kNum; ++i) {
        for(size_t j = 0; j < kNum; ++j) {
            for(size_t t = 0; t < tNum; ++t) {
                cov[i][j] += (normalizedData[t][i] - meanVec[i]) * (normalizedData[t][j] - meanVec[j]);
            }
            cov[i][j] /= (tNum - 1);
        }
    }

    // 幂迭代法提取最大特征向量
    std::vector<double> v(kNum, 1.0);
    for(int iter = 0; iter < PcaConfig::PowerIterationLimit; ++iter) {
        std::vector<double> vNext(kNum, 0.0);
        for(size_t i = 0; i < kNum; ++i) {
            for(size_t j = 0; j < kNum; ++j) vNext[i] += cov[i][j] * v[j];
        }
        double normSq = std::inner_product(vNext.begin(), vNext.end(), vNext.begin(), 0.0);
        double norm = std::sqrt(normSq) + 1e-15; // 防爆：极小量保护
        for(size_t i = 0; i < kNum; ++i) v[i] = vNext[i] / norm;
    }
    coeff = v;

    // 计算得分
    score.assign(tNum, 0.0);
    for(size_t t = 0; t < tNum; ++t) {
        for(size_t k = 0; k < kNum; ++k) {
            score[t] += (normalizedData[t][k] - meanVec[k]) * coeff[k];
        }
    }
}

} // namespace FlexMatrix::Earth::Core
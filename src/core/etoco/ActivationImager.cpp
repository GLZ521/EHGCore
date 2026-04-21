#include "ActivationImager.h"
#include "ElectrodeCoords.h"
#include <algorithm>
#include <cmath>
#include <numeric>

namespace FlexMatrix::Earth::Core {

namespace {

/**
 * @brief 计算截尾RMS，抑制运动伪影尖峰
 */
static float calculateTrimmedRms(const Eigen::VectorXf& colData, float trimRatio) {
    const int n = static_cast<int>(colData.size());
    if (n <= 0) return 0.0f;

    std::vector<float> sqVals(static_cast<size_t>(n));
    for (int i = 0; i < n; ++i) {
        sqVals[static_cast<size_t>(i)] = colData(i) * colData(i);
    }

    // 确定保留的数据量
    int keepCount = n - static_cast<int>(static_cast<float>(n) * trimRatio);
    keepCount = std::clamp(keepCount, 1, n);

    // 将前 keepCount 个较小的元素移动到数组前端
    std::nth_element(sqVals.begin(), sqVals.begin() + keepCount, sqVals.end());

    float sum = std::accumulate(sqVals.begin(), sqVals.begin() + keepCount, 0.0f);
    return std::sqrt(sum / static_cast<float>(keepCount));
}

/**
 * @brief 反距离权重插值 (IDW)
 */
static void idwInterpolate(const std::vector<float>& xCoords,
                             const std::vector<float>& yCoords,
                             const Eigen::VectorXf& featNorm,
                             int resolution,
                             std::vector<float>& imageGrid) {
    if (xCoords.empty() || featNorm.size() != static_cast<int>(xCoords.size())) return;
    imageGrid.assign(static_cast<size_t>(resolution * resolution), 0.0f);

    const float minX = *std::min_element(xCoords.begin(), xCoords.end()) - 1.0f;
    const float maxX = *std::max_element(xCoords.begin(), xCoords.end()) + 1.0f;
    const float minY = *std::min_element(yCoords.begin(), yCoords.end()) - 1.0f;
    const float maxY = *std::max_element(yCoords.begin(), yCoords.end()) + 1.0f;

    const float dx = (maxX - minX) / static_cast<float>(resolution - 1);
    const float dy = (maxY - minY) / static_cast<float>(resolution - 1);

    for (int row = 0; row < resolution; ++row) {
        float py = minY + static_cast<float>(row) * dy;
        for (int col = 0; col < resolution; ++col) {
            float px = minX + static_cast<float>(col) * dx;
            float num = 0.0f, den = 0.0f;
            bool exact = false;

            for (size_t i = 0; i < xCoords.size(); ++i) {
                float d2 = (px - xCoords[i]) * (px - xCoords[i]) + (py - yCoords[i]) * (py - yCoords[i]);
                if (d2 < 1e-5f) {
                    imageGrid[static_cast<size_t>(row * resolution + col)] = featNorm(static_cast<int>(i)) * 100.0f;
                    exact = true;
                    break;
                }
                float w = 1.0f / (d2 * d2); // 权重 = 1/d^4
                num += w * featNorm(static_cast<int>(i));
                den += w;
            }
            if (!exact && den > 0.0f) {
                imageGrid[static_cast<size_t>(row * resolution + col)] = (num / den) * 100.0f;
            }
        }
    }
}

} // anonymous namespace

ActivationImager::ActivationImager() {
    Reset();
}

void ActivationImager::Reset() {
    smoothFeat_.resize(0);
    globalMax_ = ActivationConfig::GlobalMaxInit;
    globalMin_ = 0.0f;
}

void ActivationImager::UpdateImage(const Eigen::MatrixXf& ehgFiltFinal,
                                    int fs,
                                    const Eigen::MatrixXf& spatialKernel,
                                    EHGFeature& feature) {
    // 防爆：检查基础维度
    const int availableRows = static_cast<int>(ehgFiltFinal.rows());
    const int nChannels = static_cast<int>(ehgFiltFinal.cols());
    const int rmsWinPts = ActivationConfig::RmsWindowSeconds * fs;

    if (availableRows <= 0 || nChannels <= 0) {
        feature.SetActivationFeatures(std::vector<float>(16, 0.0f));
        return;
    }

    // 1. 提取窗口数据
    const int calcRows = std::min(rmsWinPts, availableRows);
    const Eigen::MatrixXf imgData = ehgFiltFinal.bottomRows(calcRows);

    // 2. 计算各通道截尾RMS
    Eigen::VectorXf feat(nChannels);
    for (int c = 0; c < nChannels; ++c) {
        feat(c) = calculateTrimmedRms(imgData.col(c), ActivationConfig::TrimRatio);
    }

    // 3. 空间平滑（增加维度一致性检查，防爆炸）
    if (spatialKernel.rows() == nChannels && spatialKernel.cols() == nChannels) {
        feat = spatialKernel * feat;
    }

    // 4. 时间平滑 (EMA)
    if (smoothFeat_.size() != nChannels || smoothFeat_.isZero(0.0f)) {
        smoothFeat_ = feat;
    } else {
        smoothFeat_ = ActivationConfig::EmaAlpha * feat + (1.0f - ActivationConfig::EmaAlpha) * smoothFeat_;
    }

    // 5. 归一化与动态极值追踪
    const float currentMax = smoothFeat_.maxCoeff();
    const float currentMin = smoothFeat_.minCoeff();

    globalMax_ = (currentMax > globalMax_) ? currentMax : (globalMax_ * ActivationConfig::GlobalDecay);
    globalMin_ = (currentMin < globalMin_) ? currentMin : (globalMin_ * ActivationConfig::GlobalDecay + currentMin * 0.001f);

    float range = globalMax_ - globalMin_;
    if (range < ActivationConfig::MinRangeProtection) range = ActivationConfig::MinRangeProtection;

    const float eps = 1e-8f;
    Eigen::VectorXf featNorm = (smoothFeat_.array() - globalMin_) / (range + eps);
    featNorm = featNorm.cwiseMax(0.0f).cwiseMin(1.0f);

    // 6. 静息门限 (Noise Gate)
    const float gate = ActivationConfig::NoiseGateLevel;
    featNorm = (featNorm.array() < gate).select(
        Eigen::VectorXf::Zero(nChannels),
        (featNorm.array() - gate) / (1.0f - gate)
    );

    // 7. Gamma校正（对比度增强）
    featNorm = featNorm.cwiseProduct(featNorm); 

    // 8. 输出16通道特征
    std::vector<float> activationFeatures(featNorm.data(), featNorm.data() + featNorm.size());
    feature.SetActivationFeatures(activationFeatures);
}

} // namespace FlexMatrix::Earth::Core
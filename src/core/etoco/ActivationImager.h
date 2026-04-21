#pragma once

#include <Eigen/Dense>
#include <vector>
#include "EHGFeature.h" 

namespace FlexMatrix::Earth::Core {

/**
 * @brief 激活热力图计算相关的工程配置常数
 */
namespace ActivationConfig {
    static constexpr float TrimRatio = 0.10f;       // 截尾RMS比例
    static constexpr int RmsWindowSeconds = 8;      // RMS计算窗口（秒）
    static constexpr float EmaAlpha = 0.05f;        // 时间平滑系数
    static constexpr float GlobalMaxInit = 0.05f;   // 初始全局最大值
    static constexpr float GlobalDecay = 0.999f;    // 极值衰减系数
    static constexpr float MinRangeProtection = 0.01f; // 最小量程保护
    static constexpr float NoiseGateLevel = 0.15f;  // 静息噪声门限
    static constexpr float GammaValue = 2.0f;       // 对比度增强Gamma
}

class ActivationImager {
public:
    ActivationImager();
    ~ActivationImager() = default;

    /**
     * @brief 核心处理函数：生成激活热力图并写入 feature
     * @note 保持原始函数签名不变
     */
    void UpdateImage(const Eigen::MatrixXf& ehgFiltFinal, 
                     int fs, 
                     const Eigen::MatrixXf& spatialKernel, 
                     EHGFeature& feature);

    /**
     * @brief 重置内部状态（清空平滑缓存和极值追踪）
     */
    void Reset();

private:
    // 内部平滑状态（小驼峰命名）
    Eigen::VectorXf smoothFeat_;
    float globalMax_;
    float globalMin_;
};

} // namespace FlexMatrix::Earth::Core
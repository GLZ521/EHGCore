#ifndef PCA_FUSION_OPTIMIZED_H
#define PCA_FUSION_OPTIMIZED_H

#include <vector>

namespace FlexMatrix::Earth::Core {

/**
 * @brief PCA 融合算法配置常数
 */
namespace PcaConfig {
    static constexpr double NoiseThreshold = 3e-4;
    static constexpr double JaccardUpdateThreshold = 0.5;
    static constexpr double MaxStdThresholdRatio = 0.1;
    static constexpr int PowerIterationLimit = 30;
    static constexpr double BaseLevelPercentile = 0.1; // 10th percentile
    static constexpr double SoftThresholdK = 4.5e-4;
    static constexpr double SoftThresholdPower = 4.0;
}

class PcaFusionOptimized {
public:
    PcaFusionOptimized();

    /**
     * @brief PCA 融合主函数
     * @param etocoWeighted [16 x T] 空间加权输入
     * @param updateFlag 是否强制更新投影向量
     * @param ampWeight 通道权重向量
     * @param activeChIdx 活跃通道索引集
     * @return 融合后的单通道信号向量
     */
    std::vector<double> ProcessData(
        const std::vector<std::vector<double>>& etocoWeighted,
        bool updateFlag,
        const std::vector<double>& ampWeight,
        const std::vector<int>& activeChIdx);

private:
    // 内部状态持久化变量（小驼峰命名）
    std::vector<double> storedPrincipalVector; 
    std::vector<double> storedMeanVector;      
    std::vector<int> storedActiveIdx;    
    std::vector<double> storedStdDev;          

    struct NormalizationResult {
        std::vector<double> stdDevs;
        std::vector<std::vector<double>> normalizedData; // [T x K]
    };

    // 辅助：标准化活跃通道数据
    NormalizationResult NormalizeActiveChannels(
        const std::vector<std::vector<double>>& etocoWeighted,
        const std::vector<int>& lockedIdx);

    // 辅助：计算第一主成分 (幂迭代法)
    void ComputeFirstPrincipalComponent(
        const std::vector<std::vector<double>>& normalizedData, 
        std::vector<double>& coeff, 
        std::vector<double>& score,
        std::vector<double>& meanVec);
};

} // namespace FlexMatrix::Earth::Core

#endif
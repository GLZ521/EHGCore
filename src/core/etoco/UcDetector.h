#ifndef UC_DETECTOR_H
#define UC_DETECTOR_H

#include <vector>
#include <cmath>
#include <algorithm>
#include "EHGFeature.h" // 假设包含 UCEvent 定义

namespace FlexMatrix::Earth::Core {

/**
 * @brief 宫缩检测配置常数
 */
namespace UcConfig {
    static constexpr float GlobalSkipSec = 90.0f;     // 静默期（秒）
    static constexpr float WarmupPeriodSec = 300.0f;  // 学习期（秒）
    static constexpr float AlphaSlow = 0.0005f;       // 基线更新系数
    static constexpr float SigmaUpdateRate = 0.001f;  // 尺度更新系数
    static constexpr float MinUcDuration = 30.0f;     // 最短宫缩时间
    static constexpr float MaxUcDuration = 120.0f;    // 最长宫缩时间
    static constexpr float EnterThresRatio = 0.8f;    // 触发系数
    static constexpr float ExitThresRatio = 0.6f;     // 退出系数
}

class UcDetector {
public:
    UcDetector();
    ~UcDetector() = default;

    /**
     * @brief 宫缩曲线处理与逻辑检测主函数
        * @param etoco 输入的信号段（只读，不会原地修改）
     * @param step 步长（采样点数）
     * @param fs 采样率
     * @param feature 用于写回宫缩事件和状态
     */
        void Process(const std::vector<float>& etoco, int step, int fs, EHGFeature& feature);

    void Reset();

private:
    // 内部状态变量（小驼峰命名）
    long totalSamplesProcessed;
    bool isLearningDone;
    float baseline;
    float sigma;
    std::vector<float> warmupBuffer;
    
    int ucState; // 0:静止, 1:宫缩中
    float contractionStartTime;
    float currentUcPeak;

    // 内部数学工具
    float CalculateMedian(std::vector<float> data);
    float CalculateMad(const std::vector<float>& data, float currentBaseline);
};

} // namespace FlexMatrix::Earth::Core

#endif
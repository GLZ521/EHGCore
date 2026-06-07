#include "UcDetector.h"
#include "core/common/logger.h" // 假设使用项目原有的 logger
#include <numeric>

namespace FlexMatrix::Earth::Core {

UcDetector::UcDetector() {
    Reset();
}

void UcDetector::Reset() {
    totalSamplesProcessed = 0;
    isLearningDone = false;
    baseline = 0.0f;
    sigma = 1.0f;
    ucState = 0;
    contractionStartTime = 0.0f;
    currentUcPeak = 0.0f;
    warmupBuffer.clear();
}

void UcDetector::Process(const std::vector<float>& etoco, int step, int fs, EHGFeature& feature) {
    // 防爆：基础有效性检查
    if (etoco.empty() || fs <= 0) return;

    // 在本地副本上进行归一化与状态处理，避免改写调用方输入。
    std::vector<float> etoco_processed = etoco;

    totalSamplesProcessed += step;
    const float currentTime = static_cast<float>(totalSamplesProcessed) / static_cast<float>(fs);

    // 1. 静默期屏蔽：输出 0
    if (currentTime < UcConfig::GlobalSkipSec) {
        std::fill(etoco_processed.begin(), etoco_processed.end(), 0.0f);
        feature.SetInContraction(false);
        feature.SetETOCOSignal(etoco_processed);
        return;
    }

    const float effectiveTime = currentTime - UcConfig::GlobalSkipSec;

    // 2. 基线追踪逻辑
    if (effectiveTime <= UcConfig::WarmupPeriodSec) {
        // 【学习期】：收集数据计算初始基线
        warmupBuffer.insert(warmupBuffer.end(), etoco_processed.begin(), etoco_processed.end());
        baseline = CalculateMedian(warmupBuffer);
        sigma = CalculateMad(warmupBuffer, baseline);
    } else {
        // 【稳定期】：切换逻辑
        if (!isLearningDone) {
            baseline = CalculateMedian(warmupBuffer);
            sigma = CalculateMad(warmupBuffer, baseline);
            std::vector<float>().swap(warmupBuffer); // 强制释放内存，防爆
            isLearningDone = true;
        } else {
            // EMA 极慢更新基线，防止基线飘移导致误报
            float currentMean = std::accumulate(etoco_processed.begin(), etoco_processed.end(), 0.0f) / etoco_processed.size();
            baseline = (1.0f - UcConfig::AlphaSlow) * baseline + UcConfig::AlphaSlow * currentMean;
            sigma = (1.0f - UcConfig::SigmaUpdateRate) * sigma + UcConfig::SigmaUpdateRate * std::abs(currentMean - baseline);
        }
    }

    // 3. 曲线缩放与非线性切除 (归一化到 0-100 方便 UI 显示)
    // 防爆：std::max 确保分母不为 0
    const float scaleFactor = 100.0f / std::max(100.0f - baseline, 1.0f);
    float meanIntensity = 0.0f;

    for (float& val : etoco_processed) {
        val = (val - baseline) * scaleFactor;
        if (val < 0.0f) val = 0.0f; // 贴地处理
        meanIntensity += val;
    }
    meanIntensity /= static_cast<float>(etoco_processed.size());

    // 4. 宫缩状态机检测
    const float enterThres = UcConfig::EnterThresRatio * sigma;
    const float exitThres = UcConfig::ExitThresRatio * sigma;

    if (ucState == 0) {
        if (meanIntensity > enterThres) {
            ucState = 1;
            contractionStartTime = currentTime;
            currentUcPeak = meanIntensity;
        }
    } else {
        const float duration = currentTime - contractionStartTime;
        currentUcPeak = std::max(currentUcPeak, meanIntensity);
        const float dynamicExitGate = std::max(exitThres, currentUcPeak * 0.3f);

        if (duration > UcConfig::MaxUcDuration) {
            ucState = 0; // 超时强制重置
        } else if (meanIntensity < dynamicExitGate) {
            if (duration >= UcConfig::MinUcDuration) {
                // 记录宫缩事件
                UCEvent event;
                event.startTime = contractionStartTime;
                event.endTime = currentTime;
                event.duration = duration;
                feature.AddUCEvent(event);
            }
            ucState = 0;
        }
    }

    feature.SetInContraction(ucState == 1);
    feature.SetETOCOSignal(etoco_processed);
}

// 内部工具实现
float UcDetector::CalculateMedian(std::vector<float> data) {
    if (data.empty()) return 0.0f;
    const size_t n = data.size();
    std::nth_element(data.begin(), data.begin() + n / 2, data.end());
    return data[n / 2];
}

float UcDetector::CalculateMad(const std::vector<float>& data, float currentBaseline) {
    if (data.empty()) return 1.0f;
    std::vector<float> devs(data.size());
    for (size_t i = 0; i < data.size(); ++i) {
        devs[i] = std::abs(data[i] - currentBaseline);
    }
    // 1.4826 是 MAD 转标准差的比例系数
    return 1.4826f * CalculateMedian(devs);
}

} // namespace FlexMatrix::Earth::Core
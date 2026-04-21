#pragma once

/**
 * @brief 电极配置常数管理
 * 包含 4x4 网格参数、间距及物理尺寸
 */
namespace ElectrodeConfig {
    static constexpr int TotalCount = 16;
    static constexpr int GridRows = 4;
    static constexpr int GridCols = 4;
    static constexpr float SpacingCm = 2.5f;
    static constexpr float RadiusCm = 0.55f;
    // 网格中心偏移量 (4-1)/2 = 1.5
    static constexpr float CenterOffset = 1.5f;
}

/**
 * @brief 获取单个电极中心坐标（单位：cm）
 * @param electrodeIndex 电极编号，范围 1..16
 * @param xCm 输出 X 坐标指针
 * @param yCm 输出 Y 坐标指针
 */
void GetElectrodeCenter(int electrodeIndex, float *xCm, float *yCm);

/**
 * @brief 获取所有电极中心坐标
 * @param xCm X 坐标数组指针（长度至少为 16）
 * @param yCm Y 坐标数组指针（长度至少为 16）
 * @note 允许 xCm 或 yCm 为空指针，内部会自动跳过赋值
 */
void GetAllElectrodeCenters(float *xCm, float *yCm);
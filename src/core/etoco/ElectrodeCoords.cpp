#include "ElectrodeCoords.h"
#include <cmath>

/**
 * @brief 内部辅助逻辑：将电极编号映射到网格行列
 * @note 映射规则：1..16 采用列优先 (1, 5, 9, 13 为第一行)
 */
static void indexToGrid(int electrodeIndex, int &row, int &col) {
    // 逻辑：1->(0,0), 2->(1,0), 3->(2,0), 4->(3,0), 5->(0,1)...
    const int k = electrodeIndex - 1;
    row = k % ElectrodeConfig::GridRows;
    col = k / ElectrodeConfig::GridRows;
}

void getElectrodeCenter(int electrodeIndex, float *xCm, float *yCm) {
    // 1. 指针安全性检查：如果两个输出指针都为空，则无需计算
    if (!xCm && !yCm) return;

    // 2. 索引边界检查：防止计算爆炸（非法索引访问）
    if (electrodeIndex < 1 || electrodeIndex > ElectrodeConfig::TotalCount) {
        if (xCm) *xCm = 0.0f;
        if (yCm) *yCm = 0.0f;
        return;
    }

    int row = 0;
    int col = 0;
    indexToGrid(electrodeIndex, row, col);

    // 3. 物理坐标计算（数学逻辑保持不变）
    // x 向右为正，y 向上为正；第一行 (row=0) 在上方
    const float x = (static_cast<float>(col) - ElectrodeConfig::CenterOffset) * ElectrodeConfig::SpacingCm;
    const float y = (ElectrodeConfig::CenterOffset - static_cast<float>(row)) * ElectrodeConfig::SpacingCm;

    // 4. 安全赋值
    if (xCm) *xCm = x;
    if (yCm) *yCm = y;

    // 5. 数值稳定性处理：防止产生极小的浮点数噪声（如 -0.00000f）
    if (xCm && std::abs(*xCm) < 1e-6f) *xCm = 0.0f;
    if (yCm && std::abs(*yCm) < 1e-6f) *yCm = 0.0f;
}

void getAllElectrodeCenters(float *xCm, float *yCm) {
    // 防御性检查
    if (!xCm && !yCm) return;

    for (int k = 1; k <= ElectrodeConfig::TotalCount; ++k) {
        // 调用封装好的单点函数，确保逻辑复用与安全性
        // 即使 xCm 或 yCm 其中一个为 nullptr，内部也能安全处理
        getElectrodeCenter(k, 
                           xCm ? &xCm[k - 1] : nullptr, 
                           yCm ? &yCm[k - 1] : nullptr);
    }
}
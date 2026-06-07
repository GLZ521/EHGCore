/**
 * @file QrsRrPairRefiner.h
 * @brief QRS后处理 — RR成对异常修正 / 局部散乱段抑制
 *        (对应 MATLAB refine_qrs_rr_pair_patterns.m)
 *
 * 策略 (保守):
 *   1) 删除明显的短+短伪峰模式
 *   2) 若有 support_sig，则删除极近重复峰中 env 更弱者
 *   3) 可选: 长RR补点 (默认关闭)
 */

#ifndef QRSRRPAIRREFINER_H_
#define QRSRRPAIRREFINER_H_

#pragma once

#include "core/hr/offline_sliding/config/OfflineSlidingConfig.h"

#include <Eigen/Dense>

#include <vector>

DEFAULT_NAMESPACE_BEGIN
namespace OfflineSliding {

/**
 * @brief RR成对异常修正器 (静态工具类)
 *
 * 两类异常:
 *   - 短+短伪峰模式删除 (rr_prev + rr_next ≈ rr_ref)
 *   - 极近重复峰删除 (rr_prev < 0.45×rr_ref, 需 support_sig)
 *   - 可选长RR补点 (默认关闭)
 */
class QrsRrPairRefiner
{
public:
    QrsRrPairRefiner() = delete;

    /**
     * @brief 主入口: 对QRS序列做RR成对异常修正
     * @param qrs_in       输入QRS位置 (0-based 采样点索引)
     * @param support_sig  支持信号 (如 fecg_full)，用于比较局部峰强弱；空则跳过相关步骤
     * @param fs           采样率 (Hz)
     * @return 修正后的QRS位置 (已排序去重)
     */
    static std::vector<int> Refine(const std::vector<int>& qrs_in,
                                   const Eigen::VectorXd& support_sig,
                                   int fs);

    /**
     * @brief 重载: 无支持信号版本 (仅做短+短伪峰删除)
     */
    static std::vector<int> Refine(const std::vector<int>& qrs_in, int fs);

private:
    // -------- 配置常量 (对应 MATLAB cfg 字段) --------

    static constexpr bool   kEnableRemovePairDuplicate       = true;
    static constexpr bool   kEnableRemoveVeryCloseWithSupport = true;
    static constexpr bool   kEnableInsertMissing             = true;    // 启用长RR补峰 (学习自旧 Montage complementRecentRRIntervals)

    static constexpr double kShortPairRatio   = 0.72;   // 短+短判定阈值
    static constexpr double kMergeTolRatio    = 0.22;   // rr_prev + rr_next ≈ rr_ref 容差
    static constexpr double kVeryShortRatio   = 0.45;   // 极近重复峰阈值

    static constexpr double kLongRatio        = 1.75;   // 长RR判定倍率
    static constexpr double kInsertSearchRatio = 0.18;  // 补点搜索半径
    static constexpr double kInsertAmpRel     = 0.30;   // 补点幅值门限
    static constexpr int    kMaxPass          = 2;      // 最大迭代轮数

    // -------- 内部子步骤 --------

    /**
     * @brief 从支持信号构造局部峰支持包络
     *        允许含 NaN (线性插值填充小段NaN)
     */
    static Eigen::VectorXd BuildSupportEnv(const Eigen::VectorXd& support_sig, int fs);

    /**
     * @brief 计算局部参考RR (以 i_mid 为中心, 前后 hist_n 个间期的中值)
     */
    static double ComputeLocalRrRef(const std::vector<int>& qrs,
                                    int i_mid,
                                    int hist_n);

    /**
     * @brief 计算边缘局部参考RR (用于极近重复峰判定)
     */
    static double ComputeLocalRrRefForEdge(const std::vector<int>& qrs,
                                           int i_right,
                                           int hist_n);

    /**
     * @brief 可选: 从支持包络补插漏检峰
     *        仅在 gap > 1.75×rr_ref && gap < 2.8×rr_ref 时尝试中点搜索
     */
    static std::vector<int> InsertMissingFromSupport(const std::vector<int>& qrs_in,
                                                     const Eigen::VectorXd& env,
                                                     int fs);

    /**
     * @brief 安全取包络值，越界或非有限值返回 0
     */
    static double PeakSupport(const Eigen::VectorXd& env, int idx);
};

} // namespace OfflineSliding
DEFAULT_NAMESPACE_END

#endif // QRSRRPAIRREFINER_H_

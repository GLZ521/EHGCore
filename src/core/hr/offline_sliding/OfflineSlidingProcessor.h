/**
 * @file OfflineSlidingProcessor.h
 * @brief 顶层滑窗处理器 — 离线模式完整 pipeline
 *        (ported from test0423.m)
 *
 * 流程:
 *   Part A: 滑窗循环 (默认 45s 窗 / 15s 步, 可由配置覆盖)
 *     - SingleWindowProcessor::Process()
 *     - SelectBestFecg() — 选最佳胎心源
 *     - AlignToPrevWindow() — 窗间极性对齐
 *     - 尾段拼接
 *   Part B: 全局后处理
 *     - QrsRrPairRefiner::Refine()
 *     - FhrGridBuilder::Build()
 *     - FhrBinContinuity::Apply()
 *     - BadRunAnalyzer::Analyze()
 *     - FhrBadBinRepairer::Repair()
 *     - FhrScatterRepairer::Repair()
 */

#ifndef OFFLINESLIDINGPROCESSOR_H_
#define OFFLINESLIDINGPROCESSOR_H_

#pragma once

#include "core/hr/offline_sliding/SingleWindowProcessor.h"
#include "core/hr/offline_sliding/config/OfflineSlidingConfig.h"
#include "core/hr/offline_sliding/qrs/QrsRrPairRefiner.h"
#include "core/hr/offline_sliding/qrs/QrsToBpm.h"
#include "core/hr/offline_sliding/qrs/QrsOverlapRescue.h"

#include "core/hr/offline_sliding/fhr/FhrGridBuilder.h"
#include "core/hr/offline_sliding/fhr/FhrBinContinuity.h"
#include "core/hr/offline_sliding/fhr/BadRunAnalyzer.h"
#include "core/hr/offline_sliding/fhr/FhrBadBinRepairer.h"
#include "core/hr/offline_sliding/fhr/FhrScatterRepairer.h"


#include <Eigen/Dense>

#include <vector>
#include <cmath>
#include <limits>

DEFAULT_NAMESPACE_BEGIN
namespace OfflineSliding {
    struct RejectedFetalSegment {
        int win_id = -1;
        int start_sample = -1;
        int end_sample = -1;   // exclusive, [start_sample, end_sample)
    
        int raw_count = 0;
        double raw_bpm = std::numeric_limits<double>::quiet_NaN();
        double raw_rr_med_sec = std::numeric_limits<double>::quiet_NaN();
        double raw_overlap = 0.0;
        bool maternal_like = false;
    };
// ============================================================
//  OfflineSlidingResult — 顶层输出结构体
// ============================================================

struct OfflineSlidingResult
{
    // -------- 拼接后的完整胎心信号 --------
    Eigen::VectorXd fecg_full;                ///< 拼接后的单通道胎心源 (N samples)

    // -------- 拼接后的完整母亲信号 --------
    Eigen::VectorXd mecg_full;                ///< 拼接后的单通道母亲ECG源 (N samples)

    // -------- 全局 QRS --------
    std::vector<int> qrs_global;              ///< 全局胎儿 QRS 位置 (0-based)
    std::vector<int> qrs_global_rrfix;        ///< RR 成对修正后的胎儿 QRS
    std::vector<int> qrs_maternal_global;     ///< 全局母亲 QRS 位置 (0-based)

    // -------- FHR 栅格 --------
    Eigen::VectorXd t_grid;                   ///< FHR 时间轴 (@ 4Hz)
    Eigen::VectorXd fhr_grid;                 ///< FhrGridBuilder 输出 (含 NaN)
    Eigen::VectorXd fhr_grid_cont;            ///< bin continuity 后的 FHR
    Eigen::VectorXd fhr_grid_final;           ///< 最终 FHR 曲线 (经 bridge + scatter 修复)

    // -------- 段级信息 --------
    std::vector<BinInfo> bin_info;            ///< 每 bin 质量统计
    std::vector<BadRunDetail> run_detail;     ///< 坏 run 溯源详情

    // -------- 修复掩码 --------
    std::vector<bool> bridge_mask;            ///< 桥接修复标识
    std::vector<bool> scatter_mask;           ///< 散乱修复标识

    // -------- 窗级诊断 --------
    std::vector<WinDiag> win_diag;            ///< 每窗诊断信息
    

    // -------- 增量模式标记 --------
    int n_provisional_bins = 0;               ///< 尾部不稳定bin数 (中间结果=2, Finalize=0)
};

// ============================================================
//  OfflineSlidingProcessor — 顶层入口类
// ============================================================

// ============================================================
//  IncrementalWindowResult — 单窗增量结果
// ============================================================

struct IncrementalWindowResult
{
    WinDiag diag;
    std::vector<int> new_qrs_fetal;      ///< 本窗新增的全局胎儿QRS
    std::vector<int> new_qrs_maternal;   ///< 本窗新增的全局母亲QRS
    int win_index = -1;                   ///< 0-based 窗口序号
    bool valid = false;                   ///< 本窗是否产出有效结果
};

// ============================================================

/**
 * @brief 顶层滑窗处理器
 *
 * 使用方式:
 * @code
 *   OfflineSlidingProcessor proc;
 *   auto result = proc.Process(ecg_matrix, fs);
 * @endcode
 */
class OfflineSlidingProcessor
{
public:
    OfflineSlidingProcessor() = default;
    ~OfflineSlidingProcessor() = default;

    /**
     * @brief 主入口: 执行完整离线滑窗 pipeline
     * @param ecg  多导心电信号 [N x n_ch] (每行一个采样点, 每列一个导联)
     * @param fs   采样率 (Hz), 通常 250
     * @return OfflineSlidingResult
     */
    OfflineSlidingResult Process(const Eigen::MatrixXd& ecg, int fs);

    // ======================== 增量模式接口 ========================

    /**
     * @brief 初始化增量处理状态 (流式模式, 无需预知总长度)
     * @param fs 采样率 (Hz)
     */
    void Init(int fs);

    /**
     * @brief 处理单个窗口 (增量模式, 缓冲区自动增长)
     * @param ecg_win 窗口数据 [off_win x n_ch]
     * @return IncrementalWindowResult
     */
    IncrementalWindowResult ProcessOneWindow(const Eigen::MatrixXd& ecg_win);

    /**
     * @brief 运行 Part B 后处理 (不修改内部状态, 可反复调用)
     * @return 当前累积数据的完整后处理结果 (n_provisional_bins=2)
     */
    OfflineSlidingResult RunPostProcessing() const;

    /**
     * @brief 最终输出 (运行 Part B + 重置状态)
     * @return 最终结果 (n_provisional_bins=0)
     */
    OfflineSlidingResult Finalize();

    // ======================== 状态查询 ========================

    int GetFs() const { return fs_; }
    int GetWinCount() const { return win_count_; }
    bool IsInitialized() const { return initialized_; }

private:
    
std::vector<RejectedFetalSegment> rejected_fetal_segments_;
std::vector<QrsRescuedSegment> overlap_rescue_history_;
static void ForceBridgePendingRejectedSegments(
    const std::vector<RejectedFetalSegment>& rejected_segments,
    const Eigen::VectorXd& t_grid,
    Eigen::VectorXd& fhr_grid,
    std::vector<bool>& bridge_mask,
    int fs);

// ======================== 滑窗参数 (默认值, Init 时可从 EHGCoreConfig 覆盖) ========================

    static constexpr double kDefaultWinLenSec  = 30.0;   ///< 默认窗长 (秒)
    static constexpr double kDefaultStepLenSec = 5.0;   ///< 默认步长 (秒)
    static constexpr double kGuardSec          = 0.15;   ///< guard 区域 (秒)

    // ======================== 后处理配置 (对应 MATLAB cfg) ========================

    /// FHR 栅格配置
    static FhrGridConfig GetFhrGridConfig();

    /// bin 连续性配置
    FhrBinConfig GetBinConfig() const;

    /// 桥接修复配置
    static FhrBridgeConfig GetBridgeConfig();

    /// 散乱修复配置
    static FhrScatterConfig GetScatterConfig();

    // ======================== 私有子方法 (Part A) ========================

    /**
     * @brief 从 yt1 多路输出中选最佳单通道胎心源
     *        (ported from select_best_fecg_from_yt1)
     * @param yt1          cfICA 输出 [n_src x N]
     * @param qrscf        当前窗 QRS 位置 (0-based)
     * @param fs           采样率
     * @param expected_len 当前窗长度 (samples)
     * @param[out] best_idx 选出的源索引 (0-based), -1 表示失败
     * @return 选出的单通道胎心源, 空则表示失败
     */
    Eigen::VectorXd SelectBestFecg(const Eigen::MatrixXd& yt1,
                                   const std::vector<int>& qrscf,
                                   int fs,
                                   int expected_len,
                                   int& best_idx);

    /**
     * @brief 窗间极性 + 尺度对齐
     *        (ported from align_to_prev_window)
     * @param fecg_win        当前窗胎心源 (in-place 修改)
     * @param prev_step_fecg  上一窗最后 step 的信号段
     * @param win_len_samples 窗长度 (samples)
     * @param step_samples    步长 (samples)
     */
    void AlignToPrevWindow(Eigen::VectorXd& fecg_win,
                           const Eigen::VectorXd& prev_step_fecg,
                           int win_len_samples,
                           int step_samples);

        /**
     * @brief 去除过于接近的 QRS (最小 RR 间期)
     * @param qrs_in     输入 QRS 位置
     * @param fs         采样率
     * @param min_rr_sec 最小 RR 间期阈值 (秒), 默认 0.2
     * @return 清洗后的 QRS 位置
     */
     static std::vector<int> RemoveTooCloseQrs(const std::vector<int>& qrs_in,
        int fs,
        double min_rr_sec = 0.2);

    /**
    * @brief 从当前窗 local QRS 中提取指定 local 区间，并转成 global sample index
    */
    std::vector<int> ExtractLocalQrsRangeToGlobal(
    const std::vector<int>& qrs_local,
    int win_start_0b,
    int local_start,
    int local_end_exclusive) const;

    /**
    * @brief 使用当前窗倒数第二个 step 的真实检测结果，救回上一窗 rejected 输出段
    */
    void TryOverlapRescueFromCurrentWindow(
    int focus_win_id,
    int win_start_0b,
    const std::vector<int>& qrscf_local);

    // ======================== 工具函数 ========================

    /**
     * @brief 安全相关系数 (向量过短或方差为零时返回 1.0)
     */
    static double SafeCorr(const Eigen::VectorXd& x, const Eigen::VectorXd& y);

    /**
     * @brief 安全 RMS
     */
    static double SafeRms(const Eigen::VectorXd& x);

    // ======================== 增量模式状态 ========================

    bool initialized_ = false;
    int fs_ = 0;
    int N_total_ = 0;              ///< 当前已覆盖的总采样点数 (动态增长)
    int off_win_ = 0;
    int off_step_ = 0;
    int guard_ = 0;
    double win_sec_ = kDefaultWinLenSec;
    double step_sec_ = kDefaultStepLenSec;
    int win_count_ = 0;               ///< 已处理窗口数
    Eigen::VectorXd prev_step_fecg_;
    Eigen::VectorXd prev_step_mecg_;
    Eigen::VectorXd fecg_full_;       ///< 拼接信号缓冲 (动态增长)
    Eigen::VectorXd mecg_full_;       ///< 拼接信号缓冲 (动态增长)
    std::vector<int> qrs_global_;
    std::vector<int> qrs_maternal_global_;
    std::vector<WinDiag> win_diag_;
    SingleWindowProcessor single_proc_;
};

} // namespace OfflineSliding
DEFAULT_NAMESPACE_END

#endif // OFFLINESLIDINGPROCESSOR_H_

/**
 * @file QrsRrTracker.cpp
 * @brief QRS后处理 — 基于RR跟踪的去重复 / 补漏清洗 实现
 */

#include "core/hr/offline_sliding/qrs/QrsRrTracker.h"
#include "core/hr/offline_sliding/qrs/FetalQrsEnhancer.h"
#include "utils/CustomMath.h"

#include <algorithm>
#include <cmath>
#include <set>
#include <numeric>
#include <limits>

DEFAULT_NAMESPACE_BEGIN
namespace OfflineSliding {

// ============================================================
// Refine: 主入口 — 去近重复 + 补漏 (最多2轮)
// ============================================================
std::vector<int> QrsRrTracker::Refine(const std::vector<int>& qrs_raw,
                                      const Eigen::MatrixXd& yt1,
                                      int fs)
{
    auto& cfg = OfflineSlidingConfig::GetInstance();

    // 去重排序 (对应 MATLAB: unique(round(qrs_raw)))
    std::set<int> unique_set(qrs_raw.begin(), qrs_raw.end());
    std::vector<int> qrs(unique_set.begin(), unique_set.end());

    if (qrs.empty()) {
        return qrs;
    }

    // -------- 构造跟踪包络 --------
    Eigen::VectorXd env = BuildTrackingEnv(yt1, fs);
    if (env.size() == 0) {
        return qrs;
    }

    int N = static_cast<int>(env.size());

    // 过滤越界索引 (MATLAB 1-based: [1, N])
    std::vector<int> qrs_valid;
    qrs_valid.reserve(qrs.size());
    for (int pos : qrs) {
        if (pos >= 1 && pos <= N) {
            qrs_valid.push_back(pos);
        }
    }
    qrs = std::move(qrs_valid);

    // -------- 阶段1: 去过近重复峰 --------
    int clean_min_rr = cfg.GetCleanMinRr();
    qrs = RemoveClosePeaks(qrs, env, clean_min_rr);

    if (qrs.size() < 3) {
        return qrs;
    }

    // -------- 阶段2: 长RR补漏 (做2轮) --------
    for (int pass = 0; pass < 2; ++pass) {
        int old_size = static_cast<int>(qrs.size());
        qrs = FillMissingBeats(qrs, env, fs);

        // 每轮补完都再做一次去近重复
        qrs = RemoveClosePeaks(qrs, env, clean_min_rr);

        // 若没有插入任何新峰则提前退出
        if (static_cast<int>(qrs.size()) <= old_size) {
            break;
        }
    }

    // 最终排序去重
    std::set<int> result_set(qrs.begin(), qrs.end());
    return std::vector<int>(result_set.begin(), result_set.end());
}

// ============================================================
// BuildTrackingEnv: 从 yt1 构造单通道跟踪包络
//   对每路做QRS增强，逐点取最大，轻微平滑，归一化
// ============================================================
Eigen::VectorXd QrsRrTracker::BuildTrackingEnv(const Eigen::MatrixXd& yt1, int fs)
{
    if (yt1.size() == 0) {
        return Eigen::VectorXd();
    }

    Eigen::MatrixXd Y = NormalizeYt1Shape(yt1);
    if (Y.size() == 0) {
        return Eigen::VectorXd();
    }

    int n_src = static_cast<int>(Y.rows());
    int N     = static_cast<int>(Y.cols());

    Eigen::VectorXd env = Eigen::VectorXd::Zero(N);

    for (int i = 0; i < n_src; ++i) {
        // 取第 i 路信号 (列向量)
        Eigen::VectorXd row_sig = Y.row(i).transpose();
        Eigen::VectorXd env_i = FetalQrsEnhancer::Enhance(row_sig, fs);

        // 逐点取最大
        for (int j = 0; j < N && j < static_cast<int>(env_i.size()); ++j) {
            if (env_i(j) > env(j)) {
                env(j) = env_i(j);
            }
        }
    }

    // 轻微平滑 (movmean, smooth_len = max(round(0.02*fs), 3))
    int smooth_len = std::max(static_cast<int>(std::round(0.02 * fs)), 3);
    {
        std::vector<double> env_vec(env.data(), env.data() + N);
        std::vector<double> smoothed = CustomMath::calc_movmean(env_vec, smooth_len);
        for (int j = 0; j < N; ++j) {
            env(j) = smoothed[j];
        }
    }

    // 归一化到 [0, 1]
    double mx = env.maxCoeff();
    if (std::isfinite(mx) && mx > std::numeric_limits<double>::epsilon()) {
        env /= mx;
    }

    return env;
}

// ============================================================
// NormalizeYt1Shape: 统一 yt1 为 [n_src x N] (行 <= 列)
// ============================================================
Eigen::MatrixXd QrsRrTracker::NormalizeYt1Shape(const Eigen::MatrixXd& yt1)
{
    if (yt1.size() == 0) {
        return Eigen::MatrixXd();
    }

    // 若为向量 (单行或单列)，统一为 1×N
    if (yt1.rows() == 1 || yt1.cols() == 1) {
        Eigen::MatrixXd Y(1, yt1.size());
        for (int j = 0; j < static_cast<int>(yt1.size()); ++j) {
            Y(0, j) = yt1(j);
        }
        return Y;
    }

    // 保证行数 <= 列数 (n_src <= N)
    if (yt1.rows() <= yt1.cols()) {
        return yt1;
    } else {
        return yt1.transpose();
    }
}

// ============================================================
// RemoveClosePeaks: 过近重复峰删除
//   若两峰间距 < min_rr，保留 env 幅值更大者
// ============================================================
std::vector<int> QrsRrTracker::RemoveClosePeaks(const std::vector<int>& qrs_in,
                                                const Eigen::VectorXd& env,
                                                int min_rr)
{
    // 排序去重
    std::set<int> s(qrs_in.begin(), qrs_in.end());
    std::vector<int> qrs(s.begin(), s.end());

    if (qrs.size() <= 1) {
        return qrs;
    }

    int N = static_cast<int>(env.size());
    std::vector<bool> keep(qrs.size(), true);

    int i = 1;
    while (i < static_cast<int>(qrs.size())) {
        if (qrs[i] - qrs[i - 1] < min_rr) {
            // 安全取包络值
            // qrs 为 1-based 样本位点，转换到 0-based 访问 env
            double s1 = (qrs[i - 1] >= 1 && qrs[i - 1] <= N) ? env(qrs[i - 1] - 1) : 0.0;
            double s2 = (qrs[i] >= 1 && qrs[i] <= N) ? env(qrs[i] - 1) : 0.0;

            if (s2 >= s1) {
                keep[i - 1] = false;  // 删前一个
            } else {
                keep[i] = false;      // 删当前
            }
        }
        ++i;
    }

    std::vector<int> result;
    result.reserve(qrs.size());
    for (size_t j = 0; j < qrs.size(); ++j) {
        if (keep[j]) {
            result.push_back(qrs[j]);
        }
    }
    return result;
}

// ============================================================
// FillMissingBeats: 单轮补漏
//   在异常长RR (gap > 1.55×rr_ref) 中间，按均分位置搜索最大峰
// ============================================================
std::vector<int> QrsRrTracker::FillMissingBeats(const std::vector<int>& qrs_in,
                                                const Eigen::VectorXd& env,
                                                int fs)
{
    auto& cfg = OfflineSlidingConfig::GetInstance();

    // 排序去重
    std::set<int> s(qrs_in.begin(), qrs_in.end());
    std::vector<int> qrs(s.begin(), s.end());

    if (qrs.size() < 3) {
        return qrs;
    }

    int N = static_cast<int>(env.size());

    // 计算 RR 间期序列
    std::vector<int> rr(qrs.size() - 1);
    for (size_t j = 0; j < rr.size(); ++j) {
        rr[j] = qrs[j + 1] - qrs[j];
    }

    // 已接受峰的典型幅值 (中值)
    std::vector<double> peak_amps;
    peak_amps.reserve(qrs.size());
    for (int pos : qrs) {
        if (pos >= 1 && pos <= N) {
            peak_amps.push_back(env(pos - 1));
        }
    }
    double ref_amp = CustomMath::calc_median(peak_amps);
    if (!std::isfinite(ref_amp) || ref_amp < std::numeric_limits<double>::epsilon()) {
        ref_amp = 0.1;
    }

    double gap_factor      = OfflineSlidingConfig::GetRrFillGapFactor();
    double search_ratio    = OfflineSlidingConfig::GetRrFillSearchRatio();
    double amp_rel         = OfflineSlidingConfig::GetRrFillAmpRel();
    int    max_insert      = OfflineSlidingConfig::GetRrMaxInsertPerGap();
    int    rr_hist_beats   = OfflineSlidingConfig::GetRrRefHistBeats();

    std::vector<int> inserted;

    for (size_t i = 0; i < rr.size(); ++i) {
        // 局部参考 RR
        double rr_ref = ComputeLocalRrRef(rr, static_cast<int>(i), rr_hist_beats);

        double gap = static_cast<double>(qrs[i + 1] - qrs[i]);

        if (gap <= gap_factor * rr_ref) {
            continue;
        }

        // 估计应补几个峰，最多补 max_insert 个
        int n_miss = std::min(
            std::max(static_cast<int>(std::round(gap / rr_ref)) - 1, 1),
            max_insert
        );

        for (int m = 1; m <= n_miss; ++m) {
            int target = qrs[i] + static_cast<int>(std::round(
                static_cast<double>(m) * gap / static_cast<double>(n_miss + 1)));
            int sw = std::max(
                static_cast<int>(std::round(search_ratio * rr_ref)),
                static_cast<int>(std::round(0.06 * fs))
            );

            int seg_s = std::max(1, target - sw);
            int seg_e = std::min(N, target + sw);

            // 不允许太靠近两侧已存在峰 (0.18*fs 安全距离)
            int safe_margin = static_cast<int>(std::round(0.18 * fs));
            seg_s = std::max(seg_s, qrs[i] + safe_margin);
            seg_e = std::min(seg_e, qrs[i + 1] - safe_margin);

            if (seg_e <= seg_s) {
                continue;
            }

            // 在 [seg_s, seg_e] 区间搜索最大值
            double mx_val = -1.0;
            int cand = seg_s;
            for (int j = seg_s; j <= seg_e; ++j) {
                if (env(j - 1) > mx_val) {
                    mx_val = env(j - 1);
                    cand = j;
                }
            }

            // 幅值门限
            if (mx_val < amp_rel * ref_amp) {
                continue;
            }

            inserted.push_back(cand);
        }
    }

    // 合并并排序去重
    for (int pos : inserted) {
        qrs.push_back(pos);
    }
    std::set<int> result_set(qrs.begin(), qrs.end());
    return std::vector<int>(result_set.begin(), result_set.end());
}

// ============================================================
// ComputeLocalRrRef: 局部参考RR (最近 hist_n 个间期的中值)
// ============================================================
double QrsRrTracker::ComputeLocalRrRef(const std::vector<int>& rr,
                                       int current_idx,
                                       int hist_n)
{
    if (rr.empty()) {
        return 1.0;
    }

    int n = static_cast<int>(rr.size());
    int s = std::max(0, current_idx - hist_n + 1);
    int e = std::min(n - 1, current_idx);

    std::vector<double> seg;
    seg.reserve(e - s + 1);
    for (int i = s; i <= e; ++i) {
        seg.push_back(static_cast<double>(rr[i]));
    }

    double rr_ref = CustomMath::calc_median(seg);

    if (!std::isfinite(rr_ref) || rr_ref <= 0.0) {
        // fallback: 全局中值
        std::vector<double> all_rr(rr.begin(), rr.end());
        rr_ref = CustomMath::calc_median(all_rr);
    }
    if (!std::isfinite(rr_ref) || rr_ref <= 0.0) {
        // fallback: 全局均值
        std::vector<double> all_rr(rr.begin(), rr.end());
        rr_ref = CustomMath::calc_mean(all_rr);
    }

    return rr_ref;
}

} // namespace OfflineSliding
DEFAULT_NAMESPACE_END

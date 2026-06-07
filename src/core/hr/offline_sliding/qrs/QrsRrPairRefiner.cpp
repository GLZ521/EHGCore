/**
 * @file QrsRrPairRefiner.cpp
 * @brief QRS后处理 — RR成对异常修正 实现
 */

#include "core/hr/offline_sliding/qrs/QrsRrPairRefiner.h"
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
// Refine (带支持信号): 主入口
// ============================================================
std::vector<int> QrsRrPairRefiner::Refine(const std::vector<int>& qrs_in,
                                          const Eigen::VectorXd& support_sig,
                                          int fs)
{
    constexpr int kRrRefHist = 6;  // 对应 MATLAB cfg.rr_ref_hist

    // 排序去重
    std::set<int> unique_set(qrs_in.begin(), qrs_in.end());
    std::vector<int> qrs(unique_set.begin(), unique_set.end());

    if (qrs.size() < 3) {
        return qrs;
    }

    // 构建支持包络 (如果有支持信号)
    Eigen::VectorXd support_env;
    if (support_sig.size() > 0) {
        support_env = BuildSupportEnv(support_sig, fs);
    }

    // -------- 迭代处理 (最多 kMaxPass 轮) --------
    for (int pass = 0; pass < kMaxPass; ++pass) {
        bool changed = false;

        // =================================================
        // 1) 删除 短+短 伪峰模式
        //    if (rr_prev < 0.72*rr_ref) && (rr_next < 0.72*rr_ref)
        //       && |rr_prev + rr_next - rr_ref| < 0.22*rr_ref
        //    → 删除中间峰
        // =================================================
        if (kEnableRemovePairDuplicate) {
            int i = 1;  // 从第2个峰开始 (0-based index 1)
            while (i < static_cast<int>(qrs.size()) - 1) {
                int rr_prev = qrs[i] - qrs[i - 1];
                int rr_next = qrs[i + 1] - qrs[i];

                double rr_ref = ComputeLocalRrRef(qrs, i, kRrRefHist);

                bool cond_short = (rr_prev < kShortPairRatio * rr_ref) &&
                                  (rr_next < kShortPairRatio * rr_ref);
                bool cond_merge = std::abs(
                    static_cast<double>(rr_prev + rr_next) - rr_ref
                ) < kMergeTolRatio * rr_ref;

                if (cond_short && cond_merge) {
                    qrs.erase(qrs.begin() + i);
                    changed = true;
                    continue;  // 删除后不递增，当前位置已变
                }

                ++i;
            }
        }

        // =================================================
        // 2) 极近重复峰删除 (需要 support_env)
        //    if rr_prev < 0.45*rr_ref → 比较 env 幅值, 保留更大者
        // =================================================
        if (kEnableRemoveVeryCloseWithSupport &&
            support_env.size() > 0 &&
            qrs.size() >= 2)
        {
            int i = 1;
            while (i < static_cast<int>(qrs.size())) {
                int rr_prev = qrs[i] - qrs[i - 1];
                double rr_ref = ComputeLocalRrRefForEdge(qrs, i, kRrRefHist);

                if (rr_prev < kVeryShortRatio * rr_ref) {
                    double s1 = PeakSupport(support_env, qrs[i - 1]);
                    double s2 = PeakSupport(support_env, qrs[i]);

                    int rm_idx = (s1 <= s2) ? (i - 1) : i;

                    qrs.erase(qrs.begin() + rm_idx);
                    changed = true;

                    // 回退一步，防止跳过相邻对
                    i = std::max(i - 1, 1);
                    continue;
                }

                ++i;
            }
        }

        // =================================================
        // 3) 可选: 长RR补点 (默认关闭)
        // =================================================
        if (kEnableInsertMissing && support_env.size() > 0 && qrs.size() >= 2) {
            std::vector<int> qrs_filled = InsertMissingFromSupport(qrs, support_env, fs);
            if (qrs_filled.size() > qrs.size()) {
                qrs = std::move(qrs_filled);
                changed = true;
            }
        }

        // 排序去重
        {
            std::set<int> s(qrs.begin(), qrs.end());
            qrs.assign(s.begin(), s.end());
        }

        if (!changed) {
            break;
        }
    }

    return qrs;
}

// ============================================================
// Refine (无支持信号重载): 仅做短+短伪峰删除
// ============================================================
std::vector<int> QrsRrPairRefiner::Refine(const std::vector<int>& qrs_in, int fs)
{
    Eigen::VectorXd empty_sig;
    return Refine(qrs_in, empty_sig, fs);
}

// ============================================================
// BuildSupportEnv: 从支持信号构造局部峰支持包络
//   填充小段NaN (线性插值), 大段NaN保零
//   然后调用 FetalQrsEnhancer::Enhance
// ============================================================
Eigen::VectorXd QrsRrPairRefiner::BuildSupportEnv(const Eigen::VectorXd& support_sig,
                                                   int fs)
{
    if (support_sig.size() == 0) {
        return Eigen::VectorXd();
    }

    int N = static_cast<int>(support_sig.size());
    Eigen::VectorXd xi = Eigen::VectorXd::Zero(N);

    // 找出有限值的索引
    std::vector<int> valid_idx;
    valid_idx.reserve(N);
    for (int i = 0; i < N; ++i) {
        if (std::isfinite(support_sig(i))) {
            valid_idx.push_back(i);
        }
    }

    if (valid_idx.empty()) {
        // 全是NaN, 返回零向量
        return Eigen::VectorXd::Zero(N);
    }

    // 线性插值填充NaN (对应 MATLAB interp1 'linear', extrapolation = 0)
    for (int i = 0; i < N; ++i) {
        if (std::isfinite(support_sig(i))) {
            xi(i) = support_sig(i);
        } else {
            // 找左右最近的有限值点做线性插值
            auto it_right = std::lower_bound(valid_idx.begin(), valid_idx.end(), i);

            if (it_right == valid_idx.begin()) {
                // 左侧无有限值, 外推为0
                xi(i) = 0.0;
            } else if (it_right == valid_idx.end()) {
                // 右侧无有限值, 外推为0
                xi(i) = 0.0;
            } else {
                int idx_r = *it_right;
                int idx_l = *(it_right - 1);
                double t = static_cast<double>(i - idx_l) /
                           static_cast<double>(idx_r - idx_l);
                xi(i) = support_sig(idx_l) * (1.0 - t) + support_sig(idx_r) * t;
            }
        }
    }

    // 调用 FetalQrsEnhancer 生成包络
    return FetalQrsEnhancer::Enhance(xi, fs);
}

// ============================================================
// ComputeLocalRrRef: 以 i_mid 为中心的局部参考RR
//   取前后 hist_n 个 RR 间期的中值
// ============================================================
double QrsRrPairRefiner::ComputeLocalRrRef(const std::vector<int>& qrs,
                                           int i_mid,
                                           int hist_n)
{
    int n_qrs = static_cast<int>(qrs.size());
    if (n_qrs < 2) {
        return 1.0;
    }

    // 构造 RR 间期
    std::vector<int> rr(n_qrs - 1);
    for (int j = 0; j < n_qrs - 1; ++j) {
        rr[j] = qrs[j + 1] - qrs[j];
    }

    // center 对应 rr 中的下标 (MATLAB: center = i_mid - 1, 1-based → C++ i_mid - 1)
    int center = i_mid - 1;  // rr_prev 对应的下标
    if (center < 0) center = 0;

    int s = std::max(0, center - hist_n + 1);
    int e = std::min(static_cast<int>(rr.size()) - 1, center + hist_n - 1);

    std::vector<double> seg;
    seg.reserve(e - s + 1);
    for (int j = s; j <= e; ++j) {
        seg.push_back(static_cast<double>(rr[j]));
    }

    double rr_ref = CustomMath::calc_median(seg);

    if (!std::isfinite(rr_ref) || rr_ref <= 0.0) {
        std::vector<double> all_rr(rr.begin(), rr.end());
        rr_ref = CustomMath::calc_median(all_rr);
    }
    if (!std::isfinite(rr_ref) || rr_ref <= 0.0) {
        std::vector<double> all_rr(rr.begin(), rr.end());
        rr_ref = CustomMath::calc_mean(all_rr);
    }

    return rr_ref;
}

// ============================================================
// ComputeLocalRrRefForEdge: 边缘 pair 的局部参考RR
//   与 ComputeLocalRrRef 逻辑相同，为语义清晰独立
// ============================================================
double QrsRrPairRefiner::ComputeLocalRrRefForEdge(const std::vector<int>& qrs,
                                                   int i_right,
                                                   int hist_n)
{
    // 逻辑与 ComputeLocalRrRef 完全一致
    return ComputeLocalRrRef(qrs, i_right, hist_n);
}

// ============================================================
// InsertMissingFromSupport: 长RR补点 (保守, 仅补一拍)
//   gap > 1.75*rr_ref && gap < 2.8*rr_ref → 在中点 ±18%rr_ref 搜索
// ============================================================
std::vector<int> QrsRrPairRefiner::InsertMissingFromSupport(
    const std::vector<int>& qrs_in,
    const Eigen::VectorXd& env,
    int fs)
{
    constexpr int kRrRefHist = 6;

    std::vector<int> qrs = qrs_in;

    if (qrs.size() < 2) {
        return qrs;
    }

    int N = static_cast<int>(env.size());

    // 典型峰幅值 (中值)
    std::vector<double> peak_amps;
    peak_amps.reserve(qrs.size());
    for (int pos : qrs) {
        if (pos >= 0 && pos < N) {
            peak_amps.push_back(env(pos));
        }
    }
    double ref_amp = CustomMath::calc_median(peak_amps);
    if (!std::isfinite(ref_amp) || ref_amp < std::numeric_limits<double>::epsilon()) {
        ref_amp = 0.1;
    }

    std::vector<int> inserted;

    for (size_t i = 0; i < qrs.size() - 1; ++i) {
        int gap = qrs[i + 1] - qrs[i];

        // 计算局部 rr_ref (基于 gap 左侧历史)
        // 构造临时 rr 序列
        std::vector<int> rr_tmp;
        for (size_t j = 0; j + 1 < qrs.size(); ++j) {
            rr_tmp.push_back(qrs[j + 1] - qrs[j]);
        }

        int s = std::max(0, static_cast<int>(i) - kRrRefHist + 1);
        int e = std::min(static_cast<int>(rr_tmp.size()) - 1,
                         static_cast<int>(i) + kRrRefHist - 1);
        std::vector<double> seg;
        for (int j = s; j <= e; ++j) {
            seg.push_back(static_cast<double>(rr_tmp[j]));
        }
        double rr_ref = CustomMath::calc_median(seg);
        if (!std::isfinite(rr_ref) || rr_ref <= 0.0) {
            std::vector<double> all(rr_tmp.begin(), rr_tmp.end());
            rr_ref = CustomMath::calc_median(all);
        }

        double gap_d = static_cast<double>(gap);
        if (gap_d > kLongRatio * rr_ref && gap_d < 2.8 * rr_ref) {
            int target = static_cast<int>(std::round(
                (static_cast<double>(qrs[i]) + static_cast<double>(qrs[i + 1])) / 2.0));
            int sw = std::max(
                static_cast<int>(std::round(kInsertSearchRatio * rr_ref)),
                static_cast<int>(std::round(0.06 * fs)));

            int seg_s = std::max(0, target - sw);
            int seg_e = std::min(N - 1, target + sw);

            if (seg_e > seg_s) {
                double mx_val = -1.0;
                int cand = seg_s;
                for (int j = seg_s; j <= seg_e; ++j) {
                    if (env(j) > mx_val) {
                        mx_val = env(j);
                        cand = j;
                    }
                }

                if (mx_val >= kInsertAmpRel * ref_amp) {
                    inserted.push_back(cand);
                }
            }
        }
    }

    // 合并
    for (int pos : inserted) {
        qrs.push_back(pos);
    }
    std::set<int> result_set(qrs.begin(), qrs.end());
    return std::vector<int>(result_set.begin(), result_set.end());
}

// ============================================================
// PeakSupport: 安全取包络值
// ============================================================
double QrsRrPairRefiner::PeakSupport(const Eigen::VectorXd& env, int idx)
{
    if (env.size() == 0 || idx < 0 || idx >= static_cast<int>(env.size())) {
        return 0.0;
    }
    double val = env(idx);
    return std::isfinite(val) ? val : 0.0;
}

} // namespace OfflineSliding
DEFAULT_NAMESPACE_END

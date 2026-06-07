/**
 * @file SourceDeduplicator.cpp
 * @brief 源信号去重器实现 (对应 MATLAB dis_spike_for_desample.m)
 */

#include "core/hr/offline_sliding/qrs/SourceDeduplicator.h"

#include <Eigen/Dense>

#include <vector>
#include <cmath>
#include <algorithm>
#include <limits>
#include <numeric>

DEFAULT_NAMESPACE_BEGIN
namespace OfflineSliding {

// ============================================================
// Public: Deduplicate
// 基于零时延绝对相关的源去�?(iterative reference-based)
// ============================================================

DeduplicateResult SourceDeduplicator::Deduplicate(const Eigen::MatrixXd& sources,
                                                   double corr_th,
                                                   int fs)
{
    DeduplicateResult result;

    const int n_src = static_cast<int>(sources.rows());
    const int N     = static_cast<int>(sources.cols());

    if (n_src == 0 || N == 0) {
        return result;
    }

    // 边缘裁剪�? max(round(fs/80), 3)
    int trim_win = std::max(static_cast<int>(std::round(static_cast<double>(fs) / 80.0)), 3);

    // 剩余索引 (0-based)
    std::vector<int> remain_idx(n_src);
    std::iota(remain_idx.begin(), remain_idx.end(), 0);

    // 剩余源矩�?(动态缩�?
    Eigen::MatrixXd remain = sources;

    while (remain.rows() > 0) {
        const int cur_rows = static_cast<int>(remain.rows());

        // 取第0行作�?reference
        Eigen::VectorXd ref_row = remain.row(0).transpose();
        result.kept_sources.conservativeResize(result.kept_sources.rows() + 1, N);
        result.kept_sources.row(result.kept_sources.rows() - 1) = ref_row.transpose();
        result.kept_indices.push_back(remain_idx[0]);

        // 获取 ref 的有效段
        Eigen::VectorXd ref_seg = GetValidSegment(ref_row, trim_win);
        if (ref_seg.size() == 0) {
            // 无效段，移除当前行继�?
            // 移除�?�?
            Eigen::MatrixXd new_remain(cur_rows - 1, N);
            if (cur_rows > 1) {
                new_remain = remain.bottomRows(cur_rows - 1);
            }
            remain = new_remain;
            remain_idx.erase(remain_idx.begin());
            continue;
        }

        // 去均�?
        ref_seg.array() -= ref_seg.mean();
        double ref_norm = ref_seg.norm();

        if (ref_norm < std::numeric_limits<double>::epsilon()) {
            // ref 能量过低，移除当前行继续
            Eigen::MatrixXd new_remain(cur_rows - 1, N);
            if (cur_rows > 1) {
                new_remain = remain.bottomRows(cur_rows - 1);
            }
            remain = new_remain;
            remain_idx.erase(remain_idx.begin());
            continue;
        }

        // 计算相关并标记重�?
        std::vector<bool> remove_mask(cur_rows, false);
        remove_mask[0] = true; // ref 自身总是移除（已保留�?

        for (int j = 1; j < cur_rows; ++j) {
            Eigen::VectorXd cur_row = remain.row(j).transpose();
            Eigen::VectorXd cur_seg = GetValidSegment(cur_row, trim_win);

            if (cur_seg.size() == 0 || cur_seg.size() != ref_seg.size()) {
                continue;
            }

            // 去均�?
            cur_seg.array() -= cur_seg.mean();
            double cur_norm = cur_seg.norm();

            if (cur_norm < std::numeric_limits<double>::epsilon()) {
                continue;
            }

            // 零时延绝对相�? c = |ref' * cur| / (norm_ref * norm_cur)
            double c = std::abs(ref_seg.dot(cur_seg)) / (ref_norm * cur_norm);
            if (c >= corr_th) {
                remove_mask[j] = true;
            }
        }

        // 移除标记为重复的�?
        std::vector<int> new_remain_idx;
        std::vector<int> keep_rows;
        for (int j = 0; j < cur_rows; ++j) {
            if (!remove_mask[j]) {
                keep_rows.push_back(j);
                new_remain_idx.push_back(remain_idx[j]);
            }
        }

        if (keep_rows.empty()) {
            break;
        }

        Eigen::MatrixXd new_remain(static_cast<int>(keep_rows.size()), N);
        for (int i = 0; i < static_cast<int>(keep_rows.size()); ++i) {
            new_remain.row(i) = remain.row(keep_rows[i]);
        }
        remain = new_remain;
        remain_idx = new_remain_idx;
    }

    return result;
}

// ============================================================
// Private: GetValidSegment
// 去边缘后返回有效�?(对应 MATLAB get_valid_seg)
// MATLAB: s = 2*trim_win+1, e = N-2*trim_win, seg = x(s:e)
// C++ 0-based: s = 2*trim_win, e = N-1-2*trim_win (inclusive)
// ============================================================

Eigen::VectorXd SourceDeduplicator::GetValidSegment(const Eigen::VectorXd& row, int trim_win)
{
    const int N = static_cast<int>(row.size());

    // MATLAB: s = 2*trim_win + 1 (1-based) -> C++: s_idx = 2*trim_win (0-based)
    // MATLAB: e = N - 2*trim_win (1-based) -> C++: e_idx = N-1 - 2*trim_win (0-based)
    int s_idx = 2 * trim_win;
    int e_idx = N - 1 - 2 * trim_win;

    if (e_idx <= s_idx) {
        // 段太短，返回整段
        return row;
    }

    int seg_len = e_idx - s_idx + 1;
    return row.segment(s_idx, seg_len);
}

} // namespace OfflineSliding
DEFAULT_NAMESPACE_END

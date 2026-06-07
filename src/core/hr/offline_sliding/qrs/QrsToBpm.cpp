/**
 * @file QrsToBpm.cpp
 * @brief QRS位置序列转BPM实现
 */

#include "core/hr/offline_sliding/qrs/QrsToBpm.h"

#include <algorithm>
#include <set>

DEFAULT_NAMESPACE_BEGIN
namespace OfflineSliding {

// ============================================================
// Convert: QRS采样点位置 -> (时间, BPM) 对
// ============================================================
BpmResult QrsToBpm::Convert(const std::vector<int>& qrs_global, int fs)
{
    BpmResult result;

    // 去重并排序 (对应 MATLAB: unique(round(qrs_global)))
    std::set<int> unique_set(qrs_global.begin(), qrs_global.end());
    std::vector<int> sorted_qrs(unique_set.begin(), unique_set.end());

    // 至少需要2个峰才能计算RR间期
    if (sorted_qrs.size() < 2) {
        result.t_bpm = Eigen::VectorXd();
        result.bpm_pts = Eigen::VectorXd();
        return result;
    }

    int n_intervals = static_cast<int>(sorted_qrs.size()) - 1;
    result.t_bpm.resize(n_intervals);
    result.bpm_pts.resize(n_intervals);

    double fs_d = static_cast<double>(fs);

    for (int i = 0; i < n_intervals; ++i) {
        int rr = sorted_qrs[i + 1] - sorted_qrs[i];  // RR间期 (采样点)
        result.bpm_pts(i) = 60.0 * fs_d / static_cast<double>(rr);

        // 时间挂到后一个峰 (0-based位置 / fs)
        result.t_bpm(i) = static_cast<double>(sorted_qrs[i + 1]) / fs_d;
    }

    return result;
}

} // namespace OfflineSliding
DEFAULT_NAMESPACE_END

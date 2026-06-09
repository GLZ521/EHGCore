#include "core/hr/offline_sliding/SingleWindowProcessor.h"

#include "FecgImpArtCanc.h"
#include "FecgDetrFilt.h"
#include "FecgNotchFilt.h"
#include "FecgICAm.h"
#include "FecgICAf.h"
#include "FecgQRSmDet.h"
#include "FecgQRSmCanc.h"

#include "FecgQRSfDet.h"
#include "yanchibaihua3.h"
#include "cfica.h"
#include "constant.h"
#include "core/common/logger.h"
#include "core/hr/offline_sliding/debug_dump.h"
#include "core/hr/offline_sliding/DebugDumpControl.h"


#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <iomanip>
#include <limits>
#include <numeric>
#include <sstream>
#include <string>
#include <vector>
#include <cstdlib>

// NOTE: header/mean.h reuses the same include guard as header/FecgICAf.h,
// so FecgICAf declaration can be hidden depending on include order.
Eigen::MatrixXf FecgICAf(const Eigen::Ref<const Eigen::MatrixXf>& Xe,
                         int fs,
                         Eigen::MatrixXf& Qica,
                         Eigen::MatrixXf& wf);

DEFAULT_NAMESPACE_BEGIN
namespace OfflineSliding {

namespace {

class ScopedTimer {
public:
    explicit ScopedTimer(const std::string& name)
        : name_(name),
          start_(std::chrono::steady_clock::now())
    {}

    ~ScopedTimer()
    {
        const auto end = std::chrono::steady_clock::now();
        const std::chrono::duration<double> duration = end - start_;
        
                LOGGER_DEBUG("[SingleWindowTimer] {} cost {:.3f} s",
                             name_,
                             duration.count());
    }

private:
    std::string name_;
    std::chrono::steady_clock::time_point start_;
};

inline void PushFuncTime(std::vector<std::string>& names,
                         std::vector<double>& times,
                         const std::string& name,
                         double sec)
{
    names.push_back(name);
    times.push_back(sec);

    LOGGER_INFO("[SingleWindowTimer] {} cost {:.6f} s", name, sec);
}

template <typename Func>
auto TimeCall(const std::string& name,
              std::vector<std::string>& names,
              std::vector<double>& times,
              Func&& func)
{
    const auto t0 = std::chrono::steady_clock::now();

    auto ret = func();

    const auto t1 = std::chrono::steady_clock::now();
    const std::chrono::duration<double> dt = t1 - t0;

    PushFuncTime(names, times, name, dt.count());

    return ret;
}

thread_local bool g_single_window_dump_enabled = false;
thread_local WindowDebugContext g_single_window_debug_ctx;
bool SingleWindowDumpEnabled()
{
    return g_single_window_dump_enabled;
}

std::vector<int> ToSortedUnique(const std::vector<int>& in)
{
    std::vector<int> out = in;
    std::sort(out.begin(), out.end());
    out.erase(std::unique(out.begin(), out.end()), out.end());
    return out;
}

void DumpCandidatesIfEnabled(const std::string& dir,
                             const std::string& name,
                             const std::vector<ReferenceCandidate>& cands)
{
    if (!SingleWindowDumpEnabled()) {
        return;
    }

    DebugDump::EnsureDir(dir);

    std::ostringstream oss;
    oss << "src_idx\tn_peaks\thr\trr_cv\tmaternal_overlap\tscore\tpeaks\n";

    oss << std::setprecision(16);

    for (const auto& c : cands) {
        oss << c.src_idx << "\t"
            << c.n_peaks << "\t"
            << c.hr << "\t"
            << c.rr_cv << "\t"
            << c.maternal_overlap << "\t"
            << c.score << "\t";

        for (size_t i = 0; i < c.peaks.size(); ++i) {
            if (i > 0) {
                oss << ",";
            }
            oss << c.peaks[i];
        }

        oss << "\n";
    }

    DebugDump::SaveText(dir, name, oss.str());
}

struct CandidateDebugRow {
    int src_idx = -1;
    int n_peaks = 0;
    double hr = std::numeric_limits<double>::quiet_NaN();
    double rr_cv = std::numeric_limits<double>::quiet_NaN();
    double maternal_overlap = std::numeric_limits<double>::quiet_NaN();
    double spike_score = std::numeric_limits<double>::quiet_NaN();
    double final_score = std::numeric_limits<double>::quiet_NaN();
    int passed = 0;
    std::string reason;
    std::vector<int> peaks;
};

struct PruneDebugRow {
    int rank = -1;
    int src_idx = -1;
    int n_peaks = 0;
    double hr = std::numeric_limits<double>::quiet_NaN();
    double rr_cv = std::numeric_limits<double>::quiet_NaN();
    double maternal_overlap = std::numeric_limits<double>::quiet_NaN();
    double score = std::numeric_limits<double>::quiet_NaN();
    int kept = 0;
    std::string reason;
    int duplicate_with_src_idx = -1;
    double duplicate_overlap = 0.0;
    std::vector<int> peaks;
};

double ComputeMaternalOverlapLocal(const std::vector<int>& peaks,
                                   const std::vector<int>& qrs_m,
                                   int tol)
{
    if (peaks.empty() || qrs_m.empty()) {
        return 0.0;
    }

    int hit = 0;

    for (int p : peaks) {
        auto it = std::lower_bound(qrs_m.begin(), qrs_m.end(), p - tol);

        if (it != qrs_m.end() && std::abs(*it - p) <= tol) {
            ++hit;
        }
    }

    return static_cast<double>(hit) / static_cast<double>(peaks.size());
}

double ComputePeakTrainOverlapLocal(const std::vector<int>& p1,
                                    const std::vector<int>& p2,
                                    int tol)
{
    if (p1.empty() || p2.empty()) {
        return 0.0;
    }

    int hit = 0;

    for (int p : p1) {
        auto it = std::lower_bound(p2.begin(), p2.end(), p - tol);

        if (it != p2.end() && std::abs(*it - p) <= tol) {
            ++hit;
        }
    }

    return static_cast<double>(hit) /
           static_cast<double>(std::max(p1.size(), p2.size()));
}

void DumpCandidateDebugRowsIfEnabled(const std::string& dir,
                                     const std::string& name,
                                     const std::vector<CandidateDebugRow>& rows)
{
    if (!SingleWindowDumpEnabled()) {
        return;
    }

    DebugDump::EnsureDir(dir);

    std::ostringstream oss;
    oss << std::setprecision(16);
    oss << "src_idx\tn_peaks\thr\trr_cv\tmaternal_overlap\tspike_score\tfinal_score\tpassed\treason\tpeaks\n";

    for (const auto& r : rows) {
        oss << r.src_idx << "\t"
            << r.n_peaks << "\t"
            << r.hr << "\t"
            << r.rr_cv << "\t"
            << r.maternal_overlap << "\t"
            << r.spike_score << "\t"
            << r.final_score << "\t"
            << r.passed << "\t"
            << r.reason << "\t";

        for (size_t i = 0; i < r.peaks.size(); ++i) {
            if (i > 0) {
                oss << ",";
            }

            oss << r.peaks[i];
        }

        oss << "\n";
    }

    DebugDump::SaveText(dir, name, oss.str());
}

void DumpPruneDebugRowsIfEnabled(const std::string& dir,
                                 const std::string& name,
                                 const std::vector<PruneDebugRow>& rows)
{
    if (!SingleWindowDumpEnabled()) {
        return;
    }

    DebugDump::EnsureDir(dir);

    std::ostringstream oss;
    oss << std::setprecision(16);
    oss << "rank\tsrc_idx\tn_peaks\thr\trr_cv\tmaternal_overlap\tscore\tkept\treason\tduplicate_with_src_idx\tduplicate_overlap\tpeaks\n";

    for (const auto& r : rows) {
        oss << r.rank << "\t"
            << r.src_idx << "\t"
            << r.n_peaks << "\t"
            << r.hr << "\t"
            << r.rr_cv << "\t"
            << r.maternal_overlap << "\t"
            << r.score << "\t"
            << r.kept << "\t"
            << r.reason << "\t"
            << r.duplicate_with_src_idx << "\t"
            << r.duplicate_overlap << "\t";

        for (size_t i = 0; i < r.peaks.size(); ++i) {
            if (i > 0) {
                oss << ",";
            }

            oss << r.peaks[i];
        }

        oss << "\n";
    }

    DebugDump::SaveText(dir, name, oss.str());
}

std::vector<ReferenceCandidate> BuildReferenceCandidatesWithDebug(
    const Eigen::MatrixXd& yc,
    const std::vector<int>& qrs_m,
    int fs,
    int sig_len,
    std::vector<CandidateDebugRow>* debug_rows)
{
    std::vector<ReferenceCandidate> out;

    if (yc.rows() == 0 || yc.cols() == 0 || fs <= 0 || sig_len <= 0) {
        return out;
    }

    auto& cfg = OfflineSlidingConfig::GetInstance();

    const int overlap_tol = cfg.GetMaternalOverlapTol();

    for (int r = 0; r < yc.rows(); ++r) {
        CandidateDebugRow dbg;
        dbg.src_idx = r;
        dbg.reason = "unknown";

        const Eigen::VectorXd sig = yc.row(r).transpose();
        const SpikeResult sp = SpikeDetector::Detect(sig, fs);

        dbg.spike_score = std::isfinite(sp.score) ? sp.score : 0.0;

        std::vector<int> peaks = ToSortedUnique(sp.peak_locs);

        peaks.erase(
            std::remove_if(peaks.begin(),
                           peaks.end(),
                           [sig_len](int x) { return x < 0 || x >= sig_len; }),
            peaks.end());

        dbg.peaks = peaks;
        dbg.n_peaks = static_cast<int>(peaks.size());

        if (peaks.size() < 3) {
            dbg.reason = "too_few_peaks";
            dbg.passed = 0;

            if (debug_rows != nullptr) {
                debug_rows->push_back(std::move(dbg));
            }

            continue;
        }

        std::vector<double> rr;
        rr.reserve(peaks.size() - 1);

        for (size_t i = 1; i < peaks.size(); ++i) {
            rr.push_back(static_cast<double>(peaks[i] - peaks[i - 1]));
        }

        const double rr_mean = std::accumulate(rr.begin(), rr.end(), 0.0) /
                               static_cast<double>(std::max<size_t>(rr.size(), 1));

        double rr_var = 0.0;

        for (double v : rr) {
            const double d = v - rr_mean;
            rr_var += d * d;
        }

        rr_var /= static_cast<double>(std::max<size_t>(rr.size(), 1));

        const double rr_std = std::sqrt(rr_var);
        const double rr_cv = rr_std / std::max(rr_mean, 1e-9);
        const double hr = 60.0 * fs / std::max(rr_mean, 1e-9);

        dbg.hr = hr;
        dbg.rr_cv = rr_cv;

        if (hr < cfg.GetHrMin() || hr > cfg.GetHrMax()) {
            dbg.reason = "hr_out_of_range";
            dbg.passed = 0;

            if (debug_rows != nullptr) {
                debug_rows->push_back(std::move(dbg));
            }

            continue;
        }

        if (rr_cv > cfg.GetRrCvMax()) {
            dbg.reason = "rr_cv_too_high";
            dbg.passed = 0;

            if (debug_rows != nullptr) {
                debug_rows->push_back(std::move(dbg));
            }

            continue;
        }

        const double overlap = ComputeMaternalOverlapLocal(peaks, qrs_m, overlap_tol);

        dbg.maternal_overlap = overlap;

        if (overlap > cfg.GetMaternalOverlapMax()) {
            dbg.reason = "maternal_overlap_too_high";
            dbg.passed = 0;

            if (debug_rows != nullptr) {
                debug_rows->push_back(std::move(dbg));
            }

            continue;
        }

        const double base_score = std::isfinite(sp.score) ? sp.score : 0.0;
        const double final_score =
            base_score
            + 0.01 * static_cast<double>(peaks.size())
            - 2.0 * overlap
            - 0.5 * rr_cv;

        dbg.final_score = final_score;
        dbg.reason = "accepted_raw";
        dbg.passed = 1;

        if (debug_rows != nullptr) {
            debug_rows->push_back(dbg);
        }

        ReferenceCandidate one;
        one.src_idx = r;
        one.local_idx = 0;
        one.peaks = std::move(peaks);
        one.n_peaks = static_cast<int>(one.peaks.size());
        one.hr = hr;
        one.rr_cv = rr_cv;
        one.maternal_overlap = overlap;
        one.score = final_score;

        out.push_back(std::move(one));
    }

    return out;
}

std::vector<ReferenceCandidate> PruneGlobalCandidatesWithDebug(
    const std::vector<ReferenceCandidate>& candidates,
    std::vector<PruneDebugRow>* debug_rows)
{
    if (candidates.empty()) {
        return {};
    }

    auto& cfg = OfflineSlidingConfig::GetInstance();

    const int max_global = cfg.GetMaxRefsGlobal();
    const int dup_tol = cfg.GetDuplicatePeakTol();

    std::vector<ReferenceCandidate> sorted = candidates;

    std::sort(sorted.begin(),
              sorted.end(),
              [](const ReferenceCandidate& a, const ReferenceCandidate& b) {
                  return a.score > b.score;
              });

    std::vector<ReferenceCandidate> kept;
    kept.reserve(static_cast<size_t>(max_global));

    for (int rank = 0; rank < static_cast<int>(sorted.size()); ++rank) {
        const auto& c = sorted[rank];

        PruneDebugRow dbg;
        dbg.rank = rank;
        dbg.src_idx = c.src_idx;
        dbg.n_peaks = c.n_peaks;
        dbg.hr = c.hr;
        dbg.rr_cv = c.rr_cv;
        dbg.maternal_overlap = c.maternal_overlap;
        dbg.score = c.score;
        dbg.peaks = c.peaks;
        dbg.kept = 0;
        dbg.reason = "unknown";
        dbg.duplicate_with_src_idx = -1;
        dbg.duplicate_overlap = 0.0;

        bool dup = false;

        for (const auto& k : kept) {
            const double ov = ComputePeakTrainOverlapLocal(c.peaks, k.peaks, dup_tol);

            if (ov >= 0.80) {
                dup = true;
                dbg.reason = "duplicate";
                dbg.duplicate_with_src_idx = k.src_idx;
                dbg.duplicate_overlap = ov;
                break;
            }
        }

        if (!dup) {
            if (static_cast<int>(kept.size()) >= max_global) {
                dbg.kept = 0;
                dbg.reason = "max_global_reached";
            } else {
                kept.push_back(c);
                dbg.kept = 1;
                dbg.reason = "kept";
            }
        }

        if (debug_rows != nullptr) {
            debug_rows->push_back(std::move(dbg));
        }

            if (static_cast<int>(kept.size()) >= max_global) {
                /*
                * 注意：
                * 这里不要 break，否则后面的候选不会有 debug 行。
                * 继续循环可以记录它们是 max_global_reached 或 duplicate。
                */
            }
    }

    return kept;
}

    Eigen::MatrixXf ToFloat(const Eigen::MatrixXd& x)
    {
        return x.cast<float>();
    }

    Eigen::MatrixXd ToDouble(const Eigen::MatrixXf& x)
    {
        return x.cast<double>();
    }

    std::string LegacyDumpRoot(int fs)
    {
        std::ostringstream oss;
        oss << DebugDump::Root() << "/single_window_fs" << fs;
    
        if (g_single_window_debug_ctx.win_id > 0) {
            oss << "/win_"
                << std::setw(6) << std::setfill('0')
                << g_single_window_debug_ctx.win_id;
        }
    
        return oss.str();
    }

std::vector<int> MatrixXiToVectorInt(const Eigen::MatrixXi& m)
{
    std::vector<int> out;
    out.reserve(static_cast<size_t>(m.size()));

    for (int r = 0; r < m.rows(); ++r) {
        for (int c = 0; c < m.cols(); ++c) {
            out.push_back(m(r, c));
        }
    }

    return out;
}

std::vector<int> MatrixSamplesToZeroBased(const Eigen::MatrixXi& m, int n_limit)
{
    std::vector<int> out;
    out.reserve(static_cast<size_t>(m.size()));

    for (int i = 0; i < m.rows(); ++i) {
        for (int j = 0; j < m.cols(); ++j) {
            int v = m(i, j);

            if (v <= 0) {
                continue;
            }

                // Legacy detectors are effectively MATLAB-style 1-based sample locations.
            v -= 1;

            if (v >= 0 && v < n_limit) {
                out.push_back(v);
            }
        }
    }

    return ToSortedUnique(out);
}

std::vector<int> MatrixSamplesKeepZeroBased(const Eigen::MatrixXi& m, int n_limit)
{
    std::vector<int> out;
    out.reserve(static_cast<size_t>(m.size()));

    for (int r = 0; r < m.rows(); ++r) {
        for (int c = 0; c < m.cols(); ++c) {
            int v = m(r, c);

            if (v >= 0 && v < n_limit) {
                out.push_back(v);
            }
        }
    }

    return ToSortedUnique(out);
}



    std::vector<int> SecondsToZeroBasedSamples(const Eigen::MatrixXf& qrs_sec,
                                           int fs,
                                           int n_limit)
{
    std::vector<int> out;
    out.reserve(static_cast<size_t>(qrs_sec.size()));

    for (int i = 0; i < qrs_sec.rows(); ++i) {
        for (int j = 0; j < qrs_sec.cols(); ++j) {
                float t = qrs_sec(i, j);

                if (!std::isfinite(t) || t <= 0.0f) {
                continue;
            }

            int s = static_cast<int>(std::lround(static_cast<double>(t) * fs));

            if (s <= 0) {
                continue;
            }

                // MATLAB sample index -> C++ zero-based sample index.
            s -= 1;

            if (s >= 0 && s < n_limit) {
                out.push_back(s);
            }
        }
    }

    return ToSortedUnique(out);
}

double Median(std::vector<double> v)
{
    if (v.empty()) {
        return 0.0;
    }

    const size_t mid = v.size() / 2;
    std::nth_element(v.begin(), v.begin() + mid, v.end());

    return v[mid];
}

double Iqr(std::vector<double> v)
{
    if (v.size() < 4) {
        return 0.0;
    }

    std::sort(v.begin(), v.end());

    const size_t q1 = v.size() / 4;
    const size_t q3 = (v.size() * 3) / 4;

    return v[q3] - v[q1];
}

void DumpMatrixIfEnabled(const std::string& dir,
                        const std::string& name,
                            const Eigen::MatrixXf& m)
{
    if (SingleWindowDumpEnabled()) {
            DebugDump::SaveMatrixDouble(ToDouble(m), dir, name);
        }
    }

    void DumpMatrixIfEnabled(const std::string& dir,
                            const std::string& name,
                            const Eigen::MatrixXd& m)
    {
        if (SingleWindowDumpEnabled()) {
            DebugDump::SaveMatrixDouble(m, dir, name);
    }
}

} // namespace

SingleWindowResult SingleWindowProcessor::Process(const Eigen::MatrixXd& ecg, int fs)
{
    WindowDebugContext empty_ctx;
    return Process(ecg, fs, empty_ctx);
}
SingleWindowResult SingleWindowProcessor::Process(const Eigen::MatrixXd& ecg,int fs,const WindowDebugContext& debug_ctx)
{
    using clock = std::chrono::steady_clock;

    g_single_window_debug_ctx = debug_ctx;

    if (debug_ctx.win_id > 0) {
        g_single_window_dump_enabled =
            DebugDumpControl::ShouldDump(debug_ctx.win_id);
    } else {
        g_single_window_dump_enabled = false;
    }

    SingleWindowResult out;
    out.fs = fs;

    const auto t_total_0 = clock::now();

    if (ecg.size() == 0 || fs <= 0) {
        return out;
    }
    OfflineSlidingConfig::GetInstance().Init(fs);

    // Normalize to legacy pipeline layout: [N x n_ch].
    Eigen::MatrixXd ecg_nxc = ecg;

    if (ecg.rows() < ecg.cols()) {
        ecg_nxc = ecg.transpose();
    }

    const int N = static_cast<int>(ecg_nxc.rows());
    const int n_ch = static_cast<int>(ecg_nxc.cols());

    if (N < 4 || n_ch < 1) {
        return out;
    }

    static std::atomic<unsigned long long> g_call_id{0};
    const unsigned long long call_id = ++g_call_id;
    LOGGER_INFO("[SW_DUMP_CTRL] call={} win_id={} t=[{:.3f},{:.3f}) "
        "sample=[{}, {}) dump_enabled={}",
        call_id,
        g_single_window_debug_ctx.win_id,
        g_single_window_debug_ctx.t_start_sec,
        g_single_window_debug_ctx.t_end_sec,
        g_single_window_debug_ctx.start_sample,
        g_single_window_debug_ctx.end_sample,
        SingleWindowDumpEnabled() ? 1 : 0);
    
    const std::string dump_root = LegacyDumpRoot(fs);
    
    if (SingleWindowDumpEnabled()) {
        DebugDump::EnsureDir(dump_root);
        DebugDump::SaveMatrixDouble(ecg_nxc,
                                    dump_root + "/00_input",
                                    "ecg_double_input");
        DebugDump::SaveMatrixDouble(ecg_nxc.cast<float>().cast<double>(),
                                    dump_root + "/00_input",
                                    "ecg_f");
        DebugDump::SaveScalarInt(dump_root + "/00_input", "fs", fs);
        DebugDump::SaveScalarInt(dump_root + "/00_input", "N", N);
        DebugDump::SaveScalarInt(dump_root + "/00_input", "n_ch", n_ch);
    }
    
    Eigen::MatrixXf Xf;
    Eigen::MatrixXf Se;
    Eigen::MatrixXf Xr;
    Eigen::MatrixXf Xm;
    Eigen::MatrixXf z_nxc;
    Eigen::MatrixXf ser_nxs;
    
    Eigen::MatrixXf Qf_f;
    Eigen::MatrixXf wf_f;
    
    Eigen::MatrixXi qrsM_raw;
    int indexm = 0;
    
    std::vector<double> stage_times;
    std::vector<std::string> stage_names;

    const auto finalize = [&](const char* reason) {
        out.stage_names = stage_names;
        out.stage_times = stage_times;
        out.total_time = std::chrono::duration<double>(clock::now() - t_total_0).count();

        LOGGER_INFO("[SingleWindowProcessor] call={} reason={} total_time={:.6f}s",
                    call_id,
                    reason,
                    out.total_time);

        LOGGER_WARN("[SW_FINALIZE] call={} reason={} "
                    "qrsM_raw_shape={}x{} out.qrsM={} "
                    "Se_shape={}x{} Xr_shape={}x{} Xm_shape={}x{} "
                    "yt1_shape={}x{} yc_shape={}x{} refer_shape={}x{} "
                    "qrscf={} qrscf_raw={} qrscf_after_clean={} "
                    "yc_count={} refer_count={} qrscf_count={} qrsM_count={}",
                    call_id,
                    reason,
                    qrsM_raw.rows(),
                    qrsM_raw.cols(),
                    out.qrsM.size(),
                    Se.rows(),
                    Se.cols(),
                    Xr.rows(),
                    Xr.cols(),
                    Xm.rows(),
                    Xm.cols(),
                    out.yt1.rows(),
                    out.yt1.cols(),
                    out.yc.rows(),
                    out.yc.cols(),
                    out.refer.rows(),
                    out.refer.cols(),
                    out.qrscf.size(),
                    out.qrscf_raw.size(),
                    out.qrscf_after_clean.size(),
                    out.yc_count,
                    out.refer_count,
                    out.qrscf_count,
                    out.qrsM_count);

        for (size_t i = 0; i < out.stage_names.size() && i < out.stage_times.size(); ++i) {
            LOGGER_INFO("[SingleWindowProcessor] call={} stage={} time={:.6f}s",
                        call_id,
                        out.stage_names[i],
                        out.stage_times[i]);
        }

        if (SingleWindowDumpEnabled()) {
            std::ostringstream oss;
            oss << DebugDump::Root() << "/single_window/win_"
                << std::setw(6) << std::setfill('0')
                << g_single_window_debug_ctx.win_id;

            const std::string dir = oss.str();

            DebugDump::EnsureDir(dir);
            DebugDump::SaveScalarInt(dir, "fs", out.fs);
            DebugDump::SaveScalarDouble(dir, "total_time", out.total_time);
            DebugDump::SaveText(dir, "finalize_reason", reason);
            DebugDump::SaveScalarInt(dir, "win_id", g_single_window_debug_ctx.win_id);
            DebugDump::SaveScalarInt(dir, "start_sample", g_single_window_debug_ctx.start_sample);
            DebugDump::SaveScalarInt(dir, "end_sample", g_single_window_debug_ctx.end_sample);
            DebugDump::SaveScalarDouble(dir, "t_start_sec", g_single_window_debug_ctx.t_start_sec);
            DebugDump::SaveScalarDouble(dir, "t_end_sec", g_single_window_debug_ctx.t_end_sec);

            std::ostringstream ts;
            ts << std::setprecision(16);

            for (size_t i = 0; i < out.stage_names.size() && i < out.stage_times.size(); ++i) {
                ts << out.stage_names[i] << "\t" << out.stage_times[i] << "\n";
            }

            DebugDump::SaveText(dir, "stage_times", ts.str());

            DebugDump::SaveMatrixDouble(out.X, dir, "S1_X");
            DebugDump::SaveMatrixDouble(out.Xd, dir, "S1_Xd");
            DebugDump::SaveMatrixDouble(out.Xf, dir, "S1_Xf");
            DebugDump::SaveMatrixDouble(out.Se, dir, "S2_Se");
            DebugDump::SaveMatrixDouble(out.Xr, dir, "S2_Xr");
            DebugDump::SaveMatrixDouble(out.Xm, dir, "S2_Xm");
            DebugDump::SaveMatrixDouble(out.z, dir, "S3_z");
            DebugDump::SaveMatrixDouble(out.Qf, dir, "S3_Qf");
            DebugDump::SaveMatrixDouble(out.Ser, dir, "S4_Ser");
            DebugDump::SaveMatrixDouble(out.wf, dir, "S4_wf");
            DebugDump::SaveMatrixDouble(out.yc, dir, "S5_yc");
            DebugDump::SaveMatrixDouble(out.refer, dir, "S6_refer");
            DebugDump::SaveMatrixDouble(out.yt1, dir, "S7_yt1");

            DebugDump::SaveVectorInt32(out.qrsM, dir, "S2_qrsM");
            DebugDump::SaveVectorInt32(out.qrscf_raw, dir, "S9_qrscf_raw");
            DebugDump::SaveVectorInt32(out.qrscf_after_clean, dir, "S9_qrscf_after_clean");
            DebugDump::SaveVectorInt32(out.qrscf, dir, "S9_qrscf");

            if (out.mecg_src.size() > 0) {
                Eigen::MatrixXd mecg(out.mecg_src.size(), 1);
                mecg.col(0) = out.mecg_src;
                DebugDump::SaveMatrixDouble(mecg, dir, "S2_mecg_src");
            }
        }

        return out;
    };

    try {
        int offline_err = 0;
        float larger = 0.0f;

        // ============================================================
        // S1: Filter preprocessing
        // MATLAB:
        //   X  = FecgImpArtCanc(ECG, fs, ...)
        //   Xd = FecgDetrFilt(X, fs, ...)
        //   Xf = FecgNotchFilt(Xd, fs, ...)
        // ============================================================
        {
            const auto t0 = clock::now();

            Eigen::MatrixXf X = TimeCall(
                "S1_FecgImpArtCanc",
                stage_names,
                stage_times,
                [&]() {
                    return FecgImpArtCanc(ToFloat(ecg_nxc), fs, offline_err);
                });
            out.X = ToDouble(X);

            Eigen::MatrixXf Xd_f = TimeCall(
                "S1_FecgDetrFilt",
                stage_names,
                stage_times,
                [&]() {
                    return FecgDetrFilt(X, fs);
                });
            out.Xd = ToDouble(Xd_f);

            Xf = TimeCall(
                "S1_FecgNotchFilt",
                stage_names,
                stage_times,
                [&]() {
                    return FecgNotchFilt(Xd_f, fs, larger);
                });
            out.Xf = ToDouble(Xf);

            if (SingleWindowDumpEnabled()) {
                DebugDump::SaveMatrixDouble(out.X,
                                            dump_root + "/01_FecgImpArtCanc",
                                            "output_X_f");
                DebugDump::SaveScalarInt(dump_root + "/01_FecgImpArtCanc",
                                         "offline_err",
                                         offline_err);
            }

            if (SingleWindowDumpEnabled()) {
                DebugDump::SaveMatrixDouble(out.Xd,
                                            dump_root + "/02_FecgDetrFilt",
                                            "output_Xd_f");
            }

            if (SingleWindowDumpEnabled()) {
                DebugDump::SaveMatrixDouble(out.Xf,
                                            dump_root + "/03_FecgNotchFilt",
                                            "output_Xf_f");
                DebugDump::SaveScalarDouble(dump_root + "/03_FecgNotchFilt",
                                            "larger",
                                            static_cast<double>(larger));
            }

            stage_names.push_back("S1_filter");
            stage_times.push_back(std::chrono::duration<double>(clock::now() - t0).count());

            if (offline_err || Xf.size() == 0) {
                return finalize("S1_failed");
            }
        }

        
        {
            const auto t0 = clock::now();

            Se = TimeCall(
                "S2_FecgICAm",
                stage_names,
                stage_times,
                [&]() {
                    return FecgICAm(Xf, fs, offline_err);
                });

            qrsM_raw = TimeCall(
                "S2_FecgQRSmDet",
                stage_names,
                stage_times,
                [&]() {
                    return FecgQRSmDet(Se, fs, indexm);
                });
            // 母亲 QRS 必须在检测后立即写入 out。
            // 否则后续 FecgQRSmCanc / S3 / S4 失败时，外层拿到的是空 qrsM。
            out.qrsM = MatrixSamplesKeepZeroBased(qrsM_raw, N);
            out.qrsM_count = static_cast<int>(out.qrsM.size());

            LOGGER_INFO("[SW_DEBUG] after S2_FecgQRSmDet: call={} qrsM_raw_shape={}x{} "
                        "out.qrsM_count={} indexm={}",
                        call_id,
                        qrsM_raw.rows(),
                        qrsM_raw.cols(),
                        out.qrsM_count,
                        indexm);

            Eigen::MatrixXf ar;

            Xr = TimeCall(
                "S2_FecgQRSmCanc",
                stage_names,
                stage_times,
                [&]() {
                    return FecgQRSmCanc(Se, qrsM_raw, fs, Xm, offline_err, ar);
                });

            out.Se = ToDouble(Se);
            out.Xr = ToDouble(Xr);
            out.Xm = ToDouble(Xm);

            // 母亲源也要在 S2 阶段尽早保存。
            // 即使后面 S2_failed / S3_failed，也允许外层保留母亲 ECG 和母亲 QRS。
            if (Se.rows() > 0 && Se.cols() > 0) {
                int mecg_idx = std::clamp(indexm, 0, static_cast<int>(Se.cols()) - 1);
                out.mecg_src = Se.col(mecg_idx).cast<double>();
            } else {
                out.mecg_src = Eigen::VectorXd::Zero(N);
            }

            LOGGER_INFO("[SW_DEBUG] after S2_FecgQRSmCanc: call={} offline_err={} "
                        "Xr_shape={}x{} Xm_shape={}x{} out.qrsM_count={} mecg_src_size={}",
                        call_id,
                        offline_err,
                        Xr.rows(),
                        Xr.cols(),
                        Xm.rows(),
                        Xm.cols(),
                        out.qrsM_count,
                        out.mecg_src.size());

            if (SingleWindowDumpEnabled()) {
                DebugDump::SaveMatrixDouble(ToDouble(Xf),
                                            dump_root + "/04_FecgICAm",
                                            "input_Xf_f");
                DebugDump::SaveMatrixDouble(ToDouble(Se),
                                            dump_root + "/04_FecgICAm",
                                            "output_Se_f");
                DebugDump::SaveScalarInt(dump_root + "/04_FecgICAm",
                                         "offline_err",
                                         offline_err);
            }

            if (SingleWindowDumpEnabled()) {
                DebugDump::SaveVectorInt32(MatrixXiToVectorInt(qrsM_raw),
                                           dump_root + "/05_FecgQRSmDet",
                                           "output_qrsM");
                DebugDump::SaveVectorInt32(MatrixXiToVectorInt(qrsM_raw),
                                           dump_root + "/05_FecgQRSmDet",
                                           "output_qrsM_raw");
                DebugDump::SaveScalarInt(dump_root + "/05_FecgQRSmDet",
                                         "indexm",
                                         indexm);
            }

            if (SingleWindowDumpEnabled()) {
                DebugDump::SaveMatrixDouble(ToDouble(Se),
                                            dump_root + "/06_FecgQRSmCanc",
                                            "input_Se_f");

                DebugDump::SaveVectorInt32(MatrixXiToVectorInt(qrsM_raw),
                                           dump_root + "/06_FecgQRSmCanc",
                                           "input_qrsM");

                DebugDump::SaveMatrixDouble(ToDouble(Xr),
                                            dump_root + "/06_FecgQRSmCanc",
                                            "output_Xr_f");

                DebugDump::SaveMatrixDouble(ToDouble(Xm),
                                            dump_root + "/06_FecgQRSmCanc",
                                            "output_Xm_f");

                DebugDump::SaveMatrixDouble(ToDouble(ar),
                                            dump_root + "/06_FecgQRSmCanc",
                                            "output_ar_f");

                DebugDump::SaveScalarInt(dump_root + "/06_FecgQRSmCanc",
                                         "offline_err",
                                         offline_err);
            }

            stage_names.push_back("S2_maternal");
            stage_times.push_back(std::chrono::duration<double>(clock::now() - t0).count());

            // if (offline_err || Xr.size() == 0) {
            //     LOGGER_WARN("[SW_EARLY_RETURN] call={} reason=S2_failed offline_err={} "
            //                 "Xr_size={} qrsM_raw_shape={}x{} out.qrsM_count={} mecg_src_size={}",
            //                 call_id,
            //                 offline_err,
            //                 Xr.size(),
            //                 qrsM_raw.rows(),
            //                 qrsM_raw.cols(),
            //                 out.qrsM_count,
            //                 out.mecg_src.size());
            
            //     return finalize("S2_failed");
            // }
            if (offline_err) {
                LOGGER_WARN("[SW_WARN] call={} FecgQRSmCanc returned offline_err={}, "
                            "but Xr_shape={}x{}, Xr_size={}; continue if Xr is usable",
                            call_id,
                            offline_err,
                            Xr.rows(),
                            Xr.cols(),
                            Xr.size());
            }

            if (Xr.size() == 0 || Xr.rows() == 0 || Xr.cols() == 0) {
                LOGGER_WARN("[SW_EARLY_RETURN] call={} reason=S2_failed_empty_Xr offline_err={} "
                            "Xr_size={} qrsM_raw_shape={}x{} out.qrsM_count={} mecg_src_size={}",
                            call_id,
                            offline_err,
                            Xr.size(),
                            qrsM_raw.rows(),
                            qrsM_raw.cols(),
                            out.qrsM_count,
                            out.mecg_src.size());

                return finalize("S2_failed_empty_Xr");
            }
        }

        // Maternal outputs 已在 S2_FecgQRSmDet / S2_FecgQRSmCanc 后提前写入。
        // 这里只保留 debug dump。
        if (SingleWindowDumpEnabled()) {
            DebugDump::SaveVectorInt32(MatrixXiToVectorInt(qrsM_raw),
                                       dump_root + "/05_FecgQRSmDet",
                                       "output_qrsM_raw");
            DebugDump::SaveVectorInt32(out.qrsM,
                                       dump_root + "/05_FecgQRSmDet",
                                       "output_qrsM_zero_based");
        }

        // ============================================================
        // S3: Delayed whitening
        // MATLAB:
        //   [z,Qf,~] = yanchibaihua3(Xr', 1, 0)
        // ============================================================
        {
            const auto t0 = clock::now();

            int whitening_err = 0;
            Qf_f.resize(0, 0);

            if (SingleWindowDumpEnabled()) {
                DebugDump::SaveMatrixDouble(ToDouble(Xr),
                                            dump_root + "/07_yanchibaihua3",
                                            "input_Xr_before_transpose");
                DebugDump::SaveMatrixDouble(ToDouble(Xr.transpose()),
                                            dump_root + "/07_yanchibaihua3",
                                            "input_Xr_transpose_f");
            }

            const Eigen::MatrixXf z_tmp = TimeCall(
                "S3_yanchibaihua3",
                stage_names,
                stage_times,
                [&]() {
                    return yanchibaihua3(Xr.transpose(),
                                             R_DELAY,
                                         PO,
                                         Qf_f,
                                             whitening_err);
                });

            z_nxc = z_tmp.transpose();

            out.z = ToDouble(z_nxc);
            out.Qf = ToDouble(Qf_f);

            if (SingleWindowDumpEnabled()) {
                DebugDump::SaveMatrixDouble(ToDouble(z_tmp),
                                            dump_root + "/07_yanchibaihua3",
                                            "output_z_raw_f");
                DebugDump::SaveMatrixDouble(ToDouble(z_nxc),
                                            dump_root + "/07_yanchibaihua3",
                                            "output_z_f");
                DebugDump::SaveMatrixDouble(ToDouble(Qf_f),
                                            dump_root + "/07_yanchibaihua3",
                                            "output_Qf_f");
                DebugDump::SaveScalarInt(dump_root + "/07_yanchibaihua3",
                                         "offline_err",
                                         whitening_err);
            }

            stage_names.push_back("S3_whitening");
            stage_times.push_back(std::chrono::duration<double>(clock::now() - t0).count());

            if (whitening_err || z_nxc.size() == 0) {
                return finalize("S3_failed");
            }
        }

        // ============================================================
        // S4: ICAf source extraction
        // MATLAB:
        //   [Ser,~,wf] = FecgICAf(z', fs, ...)
        // ============================================================
        {
            const auto t0 = clock::now();

            Eigen::MatrixXf Qica_f;
            wf_f.resize(0, 0);
            ser_nxs = TimeCall(
                "S4_FecgICAf",
                stage_names,
                stage_times,
                [&]() {
                    return FecgICAf(z_nxc, fs, Qica_f, wf_f);
                });
            out.wf = ToDouble(wf_f);

            // Keep Ser as [n_src x N] to match the offline sliding pipeline semantics.
            out.Ser = ToDouble(ser_nxs.transpose());

            if (SingleWindowDumpEnabled()) {
                DebugDump::SaveMatrixDouble(ToDouble(z_nxc),
                                            dump_root + "/08_FecgICAf",
                                            "input_z_nxc_f");

                DebugDump::SaveMatrixDouble(ToDouble(Qf_f),
                                            dump_root + "/08_FecgICAf",
                                            "input_Qf_from_S3_f");

                DebugDump::SaveMatrixDouble(ToDouble(Qica_f),
                                            dump_root + "/08_FecgICAf",
                                            "output_Qica_f");

                DebugDump::SaveMatrixDouble(ToDouble(ser_nxs),
                                            dump_root + "/08_FecgICAf",
                                            "output_Ser_nxs_f");

                DebugDump::SaveMatrixDouble(ToDouble(ser_nxs.transpose()),
                                            dump_root + "/08_FecgICAf",
                                            "output_Ser_src_by_time_f");

                DebugDump::SaveMatrixDouble(ToDouble(wf_f),
                                            dump_root + "/08_FecgICAf",
                                            "output_wf_f");
            }

            stage_names.push_back("S4_icaf");
            stage_times.push_back(std::chrono::duration<double>(clock::now() - t0).count());

            if (ser_nxs.size() == 0) {
                return finalize("S4_failed");
            }
        }

        // ============================================================
        // S5-S6: Source dedup + candidate building + reference generation
        // ============================================================
        const auto t_ref_0 = clock::now();

        const DeduplicateResult dedup = TimeCall(
            "S5_SourceDeduplicator",
            stage_names,
            stage_times,
            [&]() {
                return SourceDeduplicator::Deduplicate(
                    out.Ser,
                    OfflineSlidingConfig::GetInstance().GetDisSpikeCorrTh(),
                    fs);
            });

        out.yc = dedup.kept_sources;
        out.yc_count = static_cast<int>(out.yc.rows());

        if (SingleWindowDumpEnabled()) {
            DebugDump::SaveMatrixDouble(out.yc,
                                        dump_root + "/09_SourceDeduplicator",
                                        "output_yc");
        }

        // std::vector<ReferenceCandidate> cands =
        //     BuildReferenceCandidates(out.yc, out.qrsM, fs, N);
        // cands = PruneGlobalCandidates(cands);
        // out.refer = BuildReferFromCandidates(cands, N);

        std::vector<CandidateDebugRow> candidate_debug_rows;
        std::vector<ReferenceCandidate> cands = TimeCall(
            "S5_BuildReferenceCandidates",
            stage_names,
            stage_times,
            [&]() {
                return BuildReferenceCandidatesWithDebug(out.yc,
                                                         out.qrsM,
                                                         fs,
                                                         N,
                                                         &candidate_debug_rows);
            });

        if (SingleWindowDumpEnabled()) {
            const std::string cand_dir = dump_root + "/10_ReferenceCandidates";

            DumpCandidateDebugRowsIfEnabled(cand_dir,
                                            "candidate_source_probe",
                                            candidate_debug_rows);

            DumpCandidatesIfEnabled(cand_dir,
                                    "candidates_raw",
                                    cands);
        }

        std::vector<PruneDebugRow> prune_debug_rows;

        cands = TimeCall(
            "S5_PruneGlobalCandidates",
            stage_names,
            stage_times,
            [&]() {
                return PruneGlobalCandidatesWithDebug(cands, &prune_debug_rows);
            });

        if (SingleWindowDumpEnabled()) {
            const std::string cand_dir = dump_root + "/10_ReferenceCandidates";

            DumpPruneDebugRowsIfEnabled(cand_dir,
                                        "candidate_prune_probe",
                                        prune_debug_rows);

            DumpCandidatesIfEnabled(cand_dir,
                                    "candidates_pruned",
                                    cands);
        }

        out.refer = TimeCall(
            "S6_BuildReferFromCandidates",
            stage_names,
            stage_times,
            [&]() {
                return BuildReferFromCandidates(cands, N);
            });

        out.refer_count = static_cast<int>(out.refer.rows());

        if (SingleWindowDumpEnabled()) {
            DebugDump::SaveMatrixDouble(out.refer,
                                        dump_root + "/11_BuildReferFromCandidates",
                                        "output_refer");
        }

        stage_names.push_back("S5_S6_reference");
        stage_times.push_back(std::chrono::duration<double>(clock::now() - t_ref_0).count());

        // ============================================================
        // S7: cfICA
        // ============================================================
        {
            const auto t0 = clock::now();

            if (out.refer.rows() > 0) {
                out.yt1 = Eigen::MatrixXd::Zero(out.refer.rows(), N);
                const auto t_cfica_total_0 = clock::now();

                for (int i = 0; i < out.refer.rows(); ++i) {
                    Eigen::MatrixXf wtt;
                    Eigen::MatrixXf ytt;

                    const auto t_cfica_one_0 = clock::now();

                    cfica(z_nxc.transpose(),
                        out.refer.row(i).cast<float>(),
                          fs,
                          wtt,
                          ytt);

                    if (ytt.rows() == 1 && ytt.cols() == N) {
                        out.yt1.row(i) = ytt.cast<double>();
                    } else if (ytt.cols() == 1 && ytt.rows() == N) {
                        out.yt1.row(i) = ytt.transpose().cast<double>();
                    }
                }

                const auto t_cfica_total_1 = clock::now();
                const std::chrono::duration<double> dt_cfica_total =
                    t_cfica_total_1 - t_cfica_total_0;

                PushFuncTime(stage_names,
                             stage_times,
                             "S7_cfica_total",
                             dt_cfica_total.count());
                }else {
                // No valid references: fallback to deduplicated sources to keep downstream alive.
                out.yt1 = out.yc;
            }

            if (SingleWindowDumpEnabled()) {
                DebugDump::SaveMatrixDouble(out.yt1,
                                            dump_root + "/12_cfica",
                                            "output_yt1");
            }

            stage_names.push_back("S7_cfica");
            stage_times.push_back(std::chrono::duration<double>(clock::now() - t0).count());
        }

        // ============================================================
        // S9: Fetal QRS detect + clean + RR tracking
        // ============================================================
        {
            const auto t0 = clock::now();

            int indexf = 0;

            const Eigen::MatrixXf qrs_f_sec = TimeCall(
                "S9_FecgQRSfDet",
                stage_names,
                stage_times,
                [&]() {
                    return FecgQRSfDet(out.yt1.transpose().cast<float>(),
                        fs,
                                       qrsM_raw.cast<float>(),
                                       indexf);
                });

            out.qrscf_raw = SecondsToZeroBasedSamples(qrs_f_sec, fs, N);

            out.qrscf_after_clean = TimeCall(
                "S9_CleanQrsByRr",
                stage_names,
                stage_times,
                [&]() {
                    return CleanQrsByRr(out.qrscf_raw,
                                        fs,
                                        OfflineSlidingConfig::GetInstance().GetCleanMinRr());
                });

            out.qrscf = TimeCall(
                "S9_QrsRrTracker",
                stage_names,
                stage_times,
                [&]() {
                    return QrsRrTracker::Refine(out.qrscf_after_clean, out.yt1, fs);
                });
            out.qrscf = ToSortedUnique(out.qrscf);
            out.qrscf_count = static_cast<int>(out.qrscf.size());

            if (SingleWindowDumpEnabled()) {
                DebugDump::SaveMatrixDouble(ToDouble(qrs_f_sec),
                                            dump_root + "/13_FecgQRSfDet",
                                            "output_qrscf_seconds_or_legacy_f");

                DebugDump::SaveVectorInt32(out.qrscf_raw,
                                           dump_root + "/13_FecgQRSfDet",
                                           "output_qrscf_raw_sample");

                DebugDump::SaveVectorInt32(out.qrscf_after_clean,
                                           dump_root + "/14_CleanQrsByRr",
                                           "output_qrscf_after_clean");

                DebugDump::SaveVectorInt32(out.qrscf,
                                           dump_root + "/16_Final",
                                           "qrscf_final");

                DebugDump::SaveScalarInt(dump_root + "/13_FecgQRSfDet",
                                         "indexf",
                                         indexf);
            }

            const BpmResult bpm = TimeCall(
                "S9_QrsToBpm",
                stage_names,
                stage_times,
                [&]() {
                    return QrsToBpm::Convert(out.qrscf, fs);
                });

            std::vector<double> bpm_vec;
            bpm_vec.reserve(static_cast<size_t>(bpm.bpm_pts.size()));

            for (int i = 0; i < bpm.bpm_pts.size(); ++i) {
                if (std::isfinite(bpm.bpm_pts(i))) {
                    bpm_vec.push_back(bpm.bpm_pts(i));
                }
            }

            out.hr_med = Median(bpm_vec);
            out.hr_iqr = Iqr(bpm_vec);

            stage_names.push_back("S9_qrs");
            stage_times.push_back(std::chrono::duration<double>(clock::now() - t0).count());
        }

    } catch (...) {
        return finalize("exception");
    }

    return finalize("ok");
}

std::vector<ReferenceCandidate> SingleWindowProcessor::BuildReferenceCandidates(
    const Eigen::MatrixXd& yc,
    const std::vector<int>& qrs_m,
    int fs,
    int sig_len)
{
    std::vector<ReferenceCandidate> out;

    if (yc.rows() == 0 || yc.cols() == 0 || fs <= 0 || sig_len <= 0) {
        return out;
    }

    auto& cfg = OfflineSlidingConfig::GetInstance();

    const int overlap_tol = cfg.GetMaternalOverlapTol();

    for (int r = 0; r < yc.rows(); ++r) {
        const Eigen::VectorXd sig = yc.row(r).transpose();
        const SpikeResult sp = SpikeDetector::Detect(sig, fs);

        std::vector<int> peaks = ToSortedUnique(sp.peak_locs);

        peaks.erase(
            std::remove_if(peaks.begin(),
                           peaks.end(),
                           [sig_len](int x) { return x < 0 || x >= sig_len; }),
            peaks.end());

        if (peaks.size() < 3) {
            continue;
        }

        std::vector<double> rr;
        rr.reserve(peaks.size() - 1);

        for (size_t i = 1; i < peaks.size(); ++i) {
            rr.push_back(static_cast<double>(peaks[i] - peaks[i - 1]));
        }

        const double rr_mean = std::accumulate(rr.begin(), rr.end(), 0.0) /
                               static_cast<double>(std::max<size_t>(rr.size(), 1));

        double rr_var = 0.0;

        for (double v : rr) {
            const double d = v - rr_mean;
            rr_var += d * d;
        }

        rr_var /= static_cast<double>(std::max<size_t>(rr.size(), 1));

        const double rr_std = std::sqrt(rr_var);
        const double rr_cv = rr_std / std::max(rr_mean, 1e-9);
        const double hr = 60.0 * fs / std::max(rr_mean, 1e-9);

        if (hr < cfg.GetHrMin() || hr > cfg.GetHrMax()) {
            continue;
        }

        if (rr_cv > cfg.GetRrCvMax()) {
            continue;
        }

        const double overlap = ComputeMaternalOverlap(peaks, qrs_m, overlap_tol);

        if (overlap > cfg.GetMaternalOverlapMax()) {
            continue;
        }

        ReferenceCandidate one;
        one.src_idx = r;
        one.local_idx = 0;
        one.peaks = std::move(peaks);
        one.n_peaks = static_cast<int>(one.peaks.size());
        one.hr = hr;
        one.rr_cv = rr_cv;
        one.maternal_overlap = overlap;

        const double base_score = std::isfinite(sp.score) ? sp.score : 0.0;
        one.score = base_score
                    + 0.01 * static_cast<double>(one.n_peaks)
                    - 2.0 * overlap
                    - 0.5 * rr_cv;

        out.push_back(std::move(one));
    }

    return out;
}

std::vector<ReferenceCandidate> SingleWindowProcessor::PruneGlobalCandidates(
    const std::vector<ReferenceCandidate>& candidates)
{
    if (candidates.empty()) {
        return {};
    }

    auto& cfg = OfflineSlidingConfig::GetInstance();

    const int max_global = cfg.GetMaxRefsGlobal();
    const int dup_tol = cfg.GetDuplicatePeakTol();

    std::vector<ReferenceCandidate> sorted = candidates;

    std::sort(sorted.begin(),
              sorted.end(),
              [](const ReferenceCandidate& a, const ReferenceCandidate& b) {
                  return a.score > b.score;
              });

    std::vector<ReferenceCandidate> kept;
    kept.reserve(static_cast<size_t>(max_global));

    for (const auto& c : sorted) {
        bool dup = false;

        for (const auto& k : kept) {
            const double ov = ComputePeakTrainOverlap(c.peaks, k.peaks, dup_tol);

            if (ov >= 0.80) {
                dup = true;
                break;
            }
        }

        if (!dup) {
            kept.push_back(c);

            if (static_cast<int>(kept.size()) >= max_global) {
                break;
            }
        }
    }

    return kept;
}

Eigen::MatrixXd SingleWindowProcessor::BuildReferFromCandidates(
    const std::vector<ReferenceCandidate>& candidates,
    int sig_len)
{
    if (candidates.empty() || sig_len <= 0) {
        return Eigen::MatrixXd::Zero(0, std::max(sig_len, 0));
    }

    const int half_win = std::max(OfflineSlidingConfig::GetInstance().GetReferHalfWin(), 1);

    Eigen::MatrixXd refer = Eigen::MatrixXd::Zero(static_cast<int>(candidates.size()), sig_len);

    for (int i = 0; i < static_cast<int>(candidates.size()); ++i) {
        for (int p : candidates[i].peaks) {
            const int s = std::max(0, p - half_win);
            const int e = std::min(sig_len - 1, p + half_win);

            refer.row(i).segment(s, e - s + 1).setOnes();
        }
    }

    return refer;
}

std::vector<int> SingleWindowProcessor::CleanQrsByRr(const std::vector<int>& qrs_in,
                                                     int fs,
                                                     int min_rr)
{
    if (qrs_in.empty()) {
        return {};
    }

    int min_rr_samp = min_rr;

    if (min_rr_samp <= 0) {
        min_rr_samp = OfflineSlidingConfig::GetInstance().GetCleanMinRr();
    }

    if (min_rr_samp <= 0) {
        min_rr_samp = static_cast<int>(std::round(0.25 * fs));
    }

    std::vector<int> q = ToSortedUnique(qrs_in);
    std::vector<int> out;
    out.reserve(q.size());

    out.push_back(q[0]);

    for (size_t i = 1; i < q.size(); ++i) {
        if (q[i] - out.back() >= min_rr_samp) {
            out.push_back(q[i]);
        }
    }

    return out;
}

double SingleWindowProcessor::ComputeMaternalOverlap(const std::vector<int>& peaks,
                                                     const std::vector<int>& qrs_m,
                                                     int tol)
{
    if (peaks.empty() || qrs_m.empty()) {
        return 0.0;
    }

    int hit = 0;

    for (int p : peaks) {
        auto it = std::lower_bound(qrs_m.begin(), qrs_m.end(), p - tol);

        if (it != qrs_m.end() && std::abs(*it - p) <= tol) {
            ++hit;
        }
    }

    return static_cast<double>(hit) / static_cast<double>(peaks.size());
}

double SingleWindowProcessor::ComputePeakTrainOverlap(const std::vector<int>& p1,
                                                      const std::vector<int>& p2,
                                                      int tol)
{
    if (p1.empty() || p2.empty()) {
        return 0.0;
    }

    int hit = 0;

    for (int p : p1) {
        auto it = std::lower_bound(p2.begin(), p2.end(), p - tol);

        if (it != p2.end() && std::abs(*it - p) <= tol) {
            ++hit;
        }
    }

    return static_cast<double>(hit) /
           static_cast<double>(std::max(p1.size(), p2.size()));
}

} // namespace OfflineSliding
DEFAULT_NAMESPACE_END
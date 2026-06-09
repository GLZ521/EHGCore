#pragma once



DEFAULT_NAMESPACE_BEGIN
namespace OfflineSliding {

struct WindowDebugContext {
    int win_id = -1;
    int start_sample = -1;
    int end_sample = -1;
    double t_start_sec = 0.0;
    double t_end_sec = 0.0;
};

} // namespace OfflineSliding
DEFAULT_NAMESPACE_END
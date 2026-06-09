#pragma once

#include <algorithm>
#include <cstdlib>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

DEFAULT_NAMESPACE_BEGIN
namespace OfflineSliding {
namespace DebugDumpControl {

inline std::string EnvString(const char* name,
                             const std::string& default_value = "")
{
    const char* v = std::getenv(name);
    if (!v) {
        return default_value;
    }
    return std::string(v);
}

inline std::string Trim(const std::string& s)
{
    const auto b = s.find_first_not_of(" \t\r\n");
    if (b == std::string::npos) {
        return "";
    }

    const auto e = s.find_last_not_of(" \t\r\n");
    return s.substr(b, e - b + 1);
}

inline bool ParseIntSafe(const std::string& s, int& value)
{
    try {
        size_t pos = 0;
        int v = std::stoi(s, &pos);

        if (pos != s.size()) {
            return false;
        }

        value = v;
        return true;
    } catch (...) {
        return false;
    }
}

inline std::string FocusWinSpec()
{
    return EnvString("FOCUS_WIN", "");
}

inline bool Enabled()
{
    return !FocusWinSpec().empty();
}

// 支持：
// FOCUS_WIN=20
// FOCUS_WIN=20,21,22
// FOCUS_WIN=20-25
// FOCUS_WIN=20,25-28,31
inline std::vector<int> ParseFocusWins()
{
    std::vector<int> wins;

    const std::string spec = FocusWinSpec();
    if (spec.empty()) {
        return wins;
    }

    std::stringstream ss(spec);
    std::string item;

    while (std::getline(ss, item, ',')) {
        item = Trim(item);

        if (item.empty()) {
            continue;
        }

        const auto dash_pos = item.find('-');

        if (dash_pos == std::string::npos) {
            int w = -1;

            if (ParseIntSafe(item, w) && w >= 1) {
                wins.push_back(w);
            }

            continue;
        }

        const std::string left = Trim(item.substr(0, dash_pos));
        const std::string right = Trim(item.substr(dash_pos + 1));

        int s = -1;
        int e = -1;

        if (!ParseIntSafe(left, s) || !ParseIntSafe(right, e)) {
            continue;
        }

        if (s < 1 || e < 1) {
            continue;
        }

        if (e < s) {
            std::swap(s, e);
        }

        for (int w = s; w <= e; ++w) {
            wins.push_back(w);
        }
    }

    std::sort(wins.begin(), wins.end());
    wins.erase(std::unique(wins.begin(), wins.end()), wins.end());

    return wins;
}

inline bool ShouldDump(int win_id)
{
    if (!Enabled()) {
        return false;
    }

    const std::vector<int> wins = ParseFocusWins();
    return std::binary_search(wins.begin(), wins.end(), win_id);
}

inline void PrintConfig()
{
    const std::vector<int> wins = ParseFocusWins();

    std::cout << "[DebugDumpControl] FOCUS_WIN="
              << (FocusWinSpec().empty() ? "<empty>" : FocusWinSpec())
              << std::endl;

    if (wins.empty()) {
        std::cout << "[DebugDumpControl] single-window debug dump disabled."
                  << std::endl;
    } else {
        std::cout << "[DebugDumpControl] selected focus windows:";

        for (int w : wins) {
            std::cout << " " << w;
        }

        std::cout << std::endl;
    }
}

} // namespace DebugDumpControl
} // namespace OfflineSliding
DEFAULT_NAMESPACE_END
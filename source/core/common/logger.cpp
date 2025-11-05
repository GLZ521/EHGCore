#include "logger.h"
#include "spdlog/async.h"
#include "spdlog/sinks/stdout_color_sinks.h"
#include "spdlog/sinks/rotating_file_sink.h"
#include "spdlog/sinks/stdout_color_sinks.h"

#include <fmt/format.h>
#include <fstream>
#include <iostream>
#include <spdlog/common.h>
#include <filesystem>
#include <iostream>
#define SPDLOG_MULTI_THREAD

class timestamp_file_sink : public spdlog::sinks::base_sink<std::mutex> {
public:
    timestamp_file_sink(const std::string &filename, size_t max_size)
        : filename_(filename), max_size_(max_size)
    {
        outfile_.open(filename_, std::ios::app);
    }

protected:
    void sink_it_(const spdlog::details::log_msg &msg) override {
        // 格式化消息
        spdlog::memory_buf_t formatted;
        this->formatter_->format(msg, formatted);

        // 写入日志
        outfile_ << fmt::to_string(formatted);
        outfile_.flush();

        // 检查文件大小
        if (outfile_.tellp() >= static_cast<std::streampos>(max_size_)) {
            rotate_();
        }
    }

    void flush_() override {
        outfile_.flush();
    }

private:
    void rotate_() {
        outfile_.close();

        // 构造带时间戳的文件名
        auto t = std::chrono::system_clock::to_time_t(std::chrono::system_clock::now());
        std::tm tm{};
#ifdef _WIN32
        localtime_s(&tm, &t);
#else
        localtime_r(&t, &tm);
#endif
        std::ostringstream oss;
        oss << std::filesystem::path(filename_).stem().string()
            << "_"
            << std::put_time(&tm, "%Y%m%d_%H%M%S")
            << std::filesystem::path(filename_).extension().string();

        std::filesystem::rename(filename_, std::filesystem::path(filename_).parent_path() / oss.str());

        // 创建新文件继续写入
        outfile_.open(filename_, std::ios::trunc);
    }

    std::ofstream outfile_;
    
    std::string filename_;
    size_t max_size_;
};

spdlog::level::level_enum SpdlogStringToLevel(const std::string& levelStr)
{
    static const std::unordered_map<std::string, spdlog::level::level_enum> levelMap = {
        {"trace", spdlog::level::trace},
        {"debug", spdlog::level::debug},
        {"info", spdlog::level::info},
        {"warn", spdlog::level::warn},
        {"error", spdlog::level::err},
        {"critical", spdlog::level::critical},
        {"off", spdlog::level::off}
    };

    std::string lowerStr = levelStr;
    std::transform(lowerStr.begin(), lowerStr.end(), lowerStr.begin(), ::tolower);

    auto it = levelMap.find(lowerStr);
    if (it != levelMap.end()) {
        return it->second;
    }

    // 默认值
    return spdlog::level::debug;
}

void InitSpdlog(const std::string &logLevel, const std::string &fileName)
{
    size_t maxFileSize = 10 * 1024 * 1024 ;
    std::cout << "logLevel: " << logLevel << std::endl;
    spdlog::level::level_enum level = SpdlogStringToLevel(logLevel) ;

    auto stdout_sink = std::make_shared<spdlog::sinks::stdout_color_sink_mt>();
    stdout_sink->set_level(level);

    auto file_sink = std::make_shared<timestamp_file_sink>(fileName, maxFileSize);
    file_sink->set_level(level);

    std::vector<spdlog::sink_ptr> sinks{stdout_sink, file_sink};

#ifdef SPDLOG_MULTI_THREAD
    // spdlog::init_thread_pool(8192, 1);
    try {
        // 检查线程池是否存在（通过调用 thread_pool()）
        (void)spdlog::thread_pool();
    } catch (const spdlog::spdlog_ex &) {
        std::cout << "[SPDLOG] Thread pool not found, initializing new one..." << std::endl;
        spdlog::init_thread_pool(8192, 1);
    }
    auto log = std::make_shared<spdlog::async_logger>(
        "logger", sinks.begin(), sinks.end(),
        spdlog::thread_pool(), spdlog::async_overflow_policy::block);
    spdlog::flush_every(std::chrono::seconds(3));
#else
    auto log = std::make_shared<spdlog::logger>("logger", sinks.begin(), sinks.end());
#endif

    log->set_level(level);
    log->set_pattern("[%Y-%m-%d %H:%M:%S.%e] [%^%l%$] [%s:%#] [thread %t] [%!] %v");
    log->flush_on(level);

    spdlog::set_default_logger(log);
}


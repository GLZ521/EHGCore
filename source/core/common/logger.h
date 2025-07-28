/* ===================================================================
 * Copyright (C) 2024 Hefei Jiushao Intelligent Technology Co., Ltd.
 * All rights reserved.
 *
 * This software is licensed under the GNU Affero General Public License
 * v3.0 (AGPLv3.0) or a commercial license. You may choose to use this
 * software under the terms of either license.
 *
 * For more information about the AGPLv3.0 license, please visit:
 * https://www.gnu.org/licenses/agpl-3.0.html
 * For licensing inquiries or to obtain a commercial license, please
 * contact Hefei Jiushao Intelligent Technology Co., Ltd.
 * ===================================================================
 * Author: Yu HongFeng
 */

#ifndef SYATEM_LOG_H
#define SYATEM_LOG_H

#include <string>
#define SPDLOG_ACTIVE_LEVEL SPDLOG_LEVEL_TRACE
#include "spdlog/spdlog.h"
#include "constant.h"


 // 在include spdlog.h之前定义，更改SPDLOG_XXX系列宏的日志级别


#define LOGGER_TRACE(...) SPDLOG_TRACE(__VA_ARGS__)
#define LOGGER_DEBUG(...) SPDLOG_DEBUG(__VA_ARGS__)
#define LOGGER_INFO(...) SPDLOG_INFO(__VA_ARGS__)
#define LOGGER_WARN(...) SPDLOG_WARN(__VA_ARGS__)
#define LOGGER_ERROR(...) SPDLOG_ERROR(__VA_ARGS__)
#define LOGGER_CRITICAL(...) SPDLOG_CRITICAL(__VA_ARGS__)

#define LOG_STUB LOG_INFO(" stub")



void InitSpdlog(const std::string &logLevel = "debug", const std::string &fileName = "run.log");


#endif // SYATEM_LOG_H




#include <fmt/format.h>
#include <Eigen/Dense>

/// ---- fmt ---- The formatter specialization needs to be defined in the fmt namespace.
template<typename Scalar, int Rows, int Cols, int Options, int MaxRows, int MaxCols>
struct fmt::formatter<Eigen::Matrix<Scalar, Rows, Cols, Options, MaxRows, MaxCols>> {
    constexpr auto parse(format_parse_context& ctx) { return ctx.begin(); }

    template <typename FormatContext>
    auto format(const Eigen::Matrix<Scalar, Rows, Cols, Options, MaxRows, MaxCols>& mat, FormatContext& ctx) {
        std::string result;
        for (int i = 0; i < mat.rows(); ++i) {
            for (int j = 0; j < mat.cols(); ++j) {
                result += fmt::format("{}{}", mat(i, j), (j + 1 == mat.cols() ? "" : ", "));
            }
            result += (i + 1 == mat.rows() ? "" : "\n");
        }
        return fmt::format_to(ctx.out(), "{}", result);
    }
};

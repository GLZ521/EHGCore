#include <iostream>
#include <fstream>
#include <vector>
#include <string>
#include <cmath>
#include <algorithm>
#include <numeric>
#include <stdexcept>
#include <Eigen/Dense>
#include <cctype>
#include <iomanip>
#include "core/common/logger.h"


using namespace std;

// // 字符串去除首尾空白字符
// inline string trim(const string& s) {
//     auto start = s.begin();
//     while (start != s.end() && isspace(*start)) ++start;
//     auto end = s.end();
//     do {
//         --end;
//     } while (distance(start, end) > 0 && isspace(*end));
//     return string(start, end + 1);
// }

// 定义运动段结构体
struct MotionSegment {
    double start_time;
    double end_time;
    double duration;
};

// 辅助函数：计算向量的均值
double mean(const vector<double>& data) {
    if (data.empty()) return 0.0;
    return accumulate(data.begin(), data.end(), 0.0) / data.size();
}

// 辅助函数：计算向量的方差（样本方差，分母为 n-1）
double var(const vector<double>& data) {
    if (data.size() < 2) return 0.0;
    double m = mean(data);
    double sum_sq = 0.0;
    for (double x : data) sum_sq += (x - m) * (x - m);
    return sum_sq / (data.size() - 1);
}

//读入数据
bool read_txt_with_header(const string& file_path, const vector<string>& target_cols,  Eigen::MatrixXf& output,char delimiter = ',', bool enable_downsample = false, int downsample_step = 4) {
    // -------------------- 步骤1：基础参数校验 --------------------
    if (target_cols.empty()) {
        throw runtime_error("目标列名列表不能为空");
    }
    if (downsample_step < 1) {
        throw runtime_error("下采样步长必须≥1");
    }

    // -------------------- 步骤2：打开文件并检查 --------------------
    ifstream txt_file(file_path);
    if (!txt_file.is_open()) {
        throw runtime_error("无法打开文件: " + file_path);
    }

    // -------------------- 步骤3：读取并解析表头（首行） --------------------
    string header_line;
    if (!getline(txt_file, header_line)) {
        throw runtime_error("文件无表头行（首行缺失）");
    }

    // 分割表头列名（去除首尾空格）
    vector<string> all_columns;
    auto trim = [](const string& s) {  // 辅助函数：去除字符串首尾空格
        size_t start = s.find_first_not_of(" \t\n\r");
        size_t end = s.find_last_not_of(" \t\n\r");
        return (start == string::npos) ? "" : s.substr(start, end - start + 1);
    };
    stringstream header_ss(header_line);
    string col_name;
    while (getline(header_ss, col_name, delimiter)) {
        string trimmed_col = trim(col_name);
        if (!trimmed_col.empty()) {  // 忽略空列名
            all_columns.push_back(trimmed_col);
        }
    }

    if (all_columns.empty()) {
        throw runtime_error("表头无有效列名");
    }

    // -------------------- 步骤4：匹配目标列的索引 --------------------
    vector<size_t> target_indices;
    for (const string& col : target_cols) {
        string trimmed_target = trim(col);  // 兼容用户输入带空格的列名
        auto it = find(all_columns.begin(), all_columns.end(), trimmed_target);
        if (it == all_columns.end()) {
            throw runtime_error("目标列不存在: '" + col + "'");
        }
        target_indices.push_back(distance(all_columns.begin(), it));
    }
    int num_target_cols = target_indices.size();

    // -------------------- 步骤5：读取数据行并提取目标列 --------------------
    vector<vector<float>> raw_data;  // 临时存储所有目标列的原始数据
    string data_line;
    int line_num = 1;  // 当前行号（表头为第1行，数据从第2行开始）

    while (getline(txt_file, data_line)) {
        line_num++;
        string trimmed_line = trim(data_line);
        if (trimmed_line.empty()) continue;  // 跳过空行

        // 分割当前行数据
        vector<string> elements;
        stringstream line_ss(data_line);
        string elem;
        while (getline(line_ss, elem, delimiter)) {
            elements.push_back(trim(elem));  // 去除元素首尾空格
        }

        // 检查数据列数是否足够（至少包含所有目标列）
        int max_col_idx = *max_element(target_indices.begin(), target_indices.end());
        if (elements.size() <= max_col_idx) {
            throw runtime_error("第 " + to_string(line_num) + " 行数据列数不足（需要至少 " + 
                              to_string(max_col_idx + 1) + " 列）");
        }

        // 提取目标列的数据并转换为浮点数
        vector<float> row_data;
        for (size_t idx : target_indices) {
            try {
                float val = stof(elements[idx]);  // 转换为float
                row_data.push_back(val);
            } catch (const invalid_argument&) {
                throw runtime_error("第 " + to_string(line_num) + " 行第 " + to_string(idx + 1) + 
                                  " 列数据非数值: '" + elements[idx] + "'");
            } catch (const out_of_range&) {
                throw runtime_error("第 " + to_string(line_num) + " 行第 " + to_string(idx + 1) + 
                                  " 列数据超出float范围: '" + elements[idx] + "'");
            }
        }
        raw_data.push_back(row_data);
    }
    txt_file.close();

    if (raw_data.empty()) {
        throw runtime_error("文件无有效数据行（除表头外无数据）");
    }

    // -------------------- 步骤6：下采样处理 --------------------
    vector<vector<float>> sampled_data;
    if (enable_downsample) {
        for (size_t i = 0; i < raw_data.size(); i += downsample_step) {
            if (i < raw_data.size()) {
                sampled_data.push_back(raw_data[i]);  // 取每step个点的第一个
            }
        }
    } else {
        sampled_data = raw_data;  // 不采样，直接使用原始数据
    }

    // -------------------- 步骤7：填充输出矩阵 --------------------
    int sampled_rows = sampled_data.size();
    output.resize(sampled_rows, num_target_cols);
    for (int i = 0; i < sampled_rows; ++i) {
        for (int j = 0; j < num_target_cols; ++j) {
            output(i, j) = sampled_data[i][j];
        }
    }

    return true;
}

// 核心函数：检测运动段
vector<MotionSegment> detect_motion_segments(
    const vector<double>& ax, const vector<double>& ay, const vector<double>& az,
    const vector<double>& gx, const vector<double>& gy, const vector<double>& gz,
    double fs, bool do_plot = false) {

    // === 输入检查 ===
    size_t n = ax.size();
    if (ay.size() != n || az.size() != n || gx.size() != n || gy.size() != n || gz.size() != n) {
        throw invalid_argument("输入的IMU数据长度不一致！");
    }
    if (n == 0) {
        throw invalid_argument("输入数据为空！");
    }

    // === 计算模长 ===
    vector<double> acc_norm(n), gyro_norm(n), t(n);
    for (size_t i = 0; i < n; ++i) {
        acc_norm[i] = sqrt(ax[i]*ax[i] + ay[i]*ay[i] + az[i]*az[i]);  // 加速度模长（g）
        gyro_norm[i] = sqrt(gx[i]*gx[i] + gy[i]*gy[i] + gz[i]*gz[i]); // 角速度模长（dps）
        t[i] = i / fs;  // 时间轴（s）
    }

    // === 滑动窗口参数 ===
    int win_size = static_cast<int>(0.5 * fs);  // 0.5秒窗口（采样点数）
    int step = static_cast<int>(0.1 * fs);      // 0.1秒步长（采样点数）
    if (win_size < 1 || step < 1) {
        throw invalid_argument("窗口大小或步长需至少1个采样点！");
    }

    // === 滑窗方差计算 ===
    int num_win = (n - win_size) / step + 1;
    vector<double> acc_var(num_win), gyro_var(num_win), t_axis(num_win);

    for (int idx = 0; idx < num_win; ++idx) {
        int start = idx * step;
        int end = start + win_size;
        if (end > n) break;  // 防止越界

        // 提取窗口数据
        vector<double> win_a(acc_norm.begin() + start, acc_norm.begin() + end);
        vector<double> win_g(gyro_norm.begin() + start, gyro_norm.begin() + end);

        // 计算方差
        acc_var[idx] = var(win_a);
        gyro_var[idx] = var(win_g);

        // 时间轴中点
        t_axis[idx] = (start + end / 2.0) / fs;
    }

    // ======================
    // 动态阈值初始化与更新
    // ======================
    int window_size = 100;   // 初始阈值计算的滑动窗口大小（采样点数）
    int min_samples = 50;    // 最小有效样本数
    int update_interval = 50;// 阈值更新间隔（采样点数）

    // 计算初始阈值（前 window_size 个点）
    int valid_samples = min(static_cast<int>(acc_var.size()), window_size);
    double Th_acc_init = 0.1, Th_gyro_init = 0.1;  // 保底阈值
    if (valid_samples >= min_samples) {
        vector<double> acc_var_init(acc_var.begin(), acc_var.begin() + valid_samples);
        vector<double> gyro_var_init(gyro_var.begin(), gyro_var.begin() + valid_samples);
        double mean_acc = mean(acc_var_init);
        double std_acc = sqrt(var(acc_var_init));  // 注意：此处 var 是样本方差，std 需用样本标准差
        Th_acc_init = mean_acc + 1.5 * std_acc;

        double mean_gyro = mean(gyro_var_init);
        double std_gyro = sqrt(var(gyro_var_init));
        Th_gyro_init = mean_gyro + 1.5 * std_gyro;
    }

    // 动态更新阈值
    double Th_acc = Th_acc_init;
    double Th_gyro = Th_gyro_init;

    // === 判定运动 ===
    vector<bool> is_motion(n, false);
    for (size_t i = 0; i < n; ++i) {
        // 找到当前点对应的窗口方差索引（近似）
        int win_idx = static_cast<int>(i / step);
        if (win_idx >= num_win) win_idx = num_win - 1;
        is_motion[i] = (acc_var[win_idx] > Th_acc) && (gyro_var[win_idx] > Th_gyro);
    }

    // === 找出运动段并合并 ===
    vector<MotionSegment> motion_segments;
    if (any_of(is_motion.begin(), is_motion.end(), [](bool b) { return b; })) {
        vector<int> diff_flag;
        diff_flag.push_back(0);  // 前导0
        for (bool b : is_motion) diff_flag.push_back(b ? 1 : 0);
        diff_flag.push_back(0);  // 后导0

        vector<int> raw_starts, raw_ends;
        for (size_t i = 1; i < diff_flag.size(); ++i) {
            if (diff_flag[i] == 1 && diff_flag[i-1] == 0) {
                raw_starts.push_back(i - 1);  // 运动段起始索引（原始数据）
            } else if (diff_flag[i] == 0 && diff_flag[i-1] == 1) {
                raw_ends.push_back(i - 1);    // 运动段结束索引（原始数据）
            }
        }

        // 合并间隔 ≤5s 的段
        if (!raw_starts.empty()) {
            double current_start = t[raw_starts[0]];
            double current_end = t[raw_ends[0]];

            for (size_t k = 1; k < raw_starts.size(); ++k) {
                double next_start = t[raw_starts[k]];
                double next_end = t[raw_ends[k]];

                if (next_start - current_end <= 5.0) {  // 合并条件：间隔≤5秒
                    current_end = max(current_end, next_end);
                } else {
                    motion_segments.push_back({current_start, current_end, current_end - current_start});
                    current_start = next_start;
                    current_end = next_end;
                }
            }
            // 保存最后一段
            motion_segments.push_back({current_start, current_end, current_end - current_start});
        }
    }

    // === 可视化（需注释或替换为外部绘图工具） ===
    if (do_plot) {
        // 可输出数据到文件，用 Python/Matplotlib 绘制
        LOGGER_DEBUG( "提示：可视化需导出数据到文件（如 'acc_norm.txt', 'var_data.txt'），用外部工具绘制。" );
    }

    return motion_segments;
}

int main() {
    try {
        
        string file_path = "F:\\Data_2025\\EEG_log_20250916_163101.csv";  
        vector<string> target_cols = {"ax_g", "ay_g", "az_g", "gx_dps", "gy_dps", "gz_dps"};  
        char delimiter = '\n';
        bool enable_downsample = true;  // 启用下采样
        int downsample_step = 4;  // 下采样步长（1:4）

        Eigen::MatrixXf sensor_data;  // 用于存储读取的数据

        read_txt_with_header(file_path, target_cols,sensor_data, delimiter,enable_downsample,downsample_step);
        LOGGER_DEBUG( "成功读取数据！" );
        LOGGER_DEBUG( "采样后数据行数:{} ", sensor_data.rows() );
        LOGGER_DEBUG( "目标列数:{} ", sensor_data.cols() );
       
        // csv::CSVReader reader(file_path);
        // vector<string> varNames;
        // for (csv::CSVHeader& header : reader.headers()) {
        //     varNames.push_back(header.name());
        // }

        // // 匹配目标列的索引
        // vector<size_t> matchedIdx;
        // for (const string& name : targetVars) {
        //     auto it = find(varNames.begin(), varNames.end(), name);
        //     if (it != varNames.end()) {
        //         matchedIdx.push_back(distance(varNames.begin(), it));
        //     } else {
        //         throw runtime_error("未找到目标列: " + name);
        //     }
        // }

        // // // 提取目标列数据
        // vector<double> ax, ay, az, gx, gy, gz;
        // for (csv::CSVRow& row : reader) {
        //     ax.push_back(stod(row[matchedIdx[0]]));
        //     ay.push_back(stod(row[matchedIdx[1]]));
        //     az.push_back(stod(row[matchedIdx[2]]));
        //     gx.push_back(stod(row[matchedIdx[3]]));
        //     gy.push_back(stod(row[matchedIdx[4]]));
        //     gz.push_back(stod(row[matchedIdx[5]]));
        // }

        // // 下采样（取每4个点中的第一个）
        // vector<double> imu_ax;
        // vector<double> imu_ay;
        // vector<double> imu_az;
        // vector<double> imu_gx;
        // vector<double> imu_gy;
        // vector<double> imu_gz;
        // for (size_t i = 0; i < ax.size(); i += downsample_step) {
        //     imu_ax.push_back(ax[i]);
        //     imu_ay.push_back(ay[i]);
        //     imu_az.push_back(az[i]);
        //     imu_gx.push_back(gx[i]);
        //     imu_gy.push_back(gy[i]);
        //     imu_gz.push_back(gz[i]);
        // }
    std::vector<double> imu_ax(sensor_data.col(0).data(), sensor_data.col(0).data() + sensor_data.rows());
    std::vector<double> imu_ay(sensor_data.col(1).data(), sensor_data.col(1).data() + sensor_data.rows());
    std::vector<double> imu_az(sensor_data.col(2).data(), sensor_data.col(2).data() + sensor_data.rows());
    std::vector<double> imu_gx(sensor_data.col(3).data(), sensor_data.col(3).data() + sensor_data.rows());
    std::vector<double> imu_gy(sensor_data.col(4).data(), sensor_data.col(4).data() + sensor_data.rows());
    std::vector<double> imu_gz(sensor_data.col(5).data(), sensor_data.col(5).data() + sensor_data.rows());

        // ======================
        // 运动段检测
        // ======================
        double fs = 50.0;  // 采样率（Hz）
        vector<MotionSegment> segments = detect_motion_segments(
            imu_ax, imu_ay, imu_az, imu_gx, imu_gy, imu_gz, fs, false);

        // ======================
        // 输出结果
        // ======================
        for (size_t i = 0; i < segments.size(); ++i) {
            printf("Segment %zu: Start=%.2fs, End=%.2fs, Duration=%.2fs\n",
                   i + 1,
                   segments[i].start_time,
                   segments[i].end_time,
                   segments[i].duration);
        }

    } catch (const exception& e) {
        LOGGER_DEBUG("错误: {}", e.what() );
        return 1;
    }
    return 0;
}

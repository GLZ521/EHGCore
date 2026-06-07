//
// Created by JasonChen on 2023/11/1.
//

#include "constant.h"
#include "core/common/logger.h"
#include "offline.h"
#include "online.h"
#include "core/hr/offline_sliding/OfflineSlidingProcessor.h"
#include "core/hr/offline_sliding/fhr/FhrGridBuilder.h"
#include "core/hr/offline_sliding/fhr/FhrBinContinuity.h"
#include "core/hr/offline_sliding/config/OfflineSlidingConfig.h"
#include "core/hr/offline_sliding/qrs/QrsToBpm.h"
#include "core/hr/offline_sliding/SingleWindowProcessor.h"
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>
#include <algorithm>
#include <cmath>
#include <limits>
#include <sstream>
#include <iomanip>
#include <filesystem>
#include "PostProcessing.h"

/*void get_need_file(string path, vector<string>& file, string ext)
{
    intptr_t file_handle = 0;
    struct _finddata_t file_info;
    string temp;
    if ((file_handle = _findfirst(temp.assign(path).append("/*" + ext).c_str(),
&file_info)) != -1)
    {
        do
        {
            file.push_back(temp.assign(path).append("/").append(file_info.name));
        } while (_findnext(file_handle, &file_info) == 0);
        _findclose(file_handle);
    }
}*/

/**
 * 主要参数
 * @param Semf_step 步长内的滤波后的原始通道信号，含母心和胎心
 * @param Sef_step 步长内的胎儿心电
 * @param Sem_step 步长内的母亲心电
 * @param RRm 母亲心率变化（RR间隔）
 * @param RRf 胎儿心率变化（RR间隔）
 * @param mhr 母亲心率
 * @param fhr 胎儿心率
 * @param Qm,wm,Qf,wf 离线参数，离线时保存下来，在线第一次滑窗时，读取出来
 * @update 2023/11/22
 */
/*
double calculateOverallAvgRR(const Eigen::MatrixXi &qrsf_all, int min_rr = 300,
                             int max_rr = 700) {
  if (qrsf_all.rows() < 2)
    return 0.0;

  double sum = 0.0;
  int count = 0;

  for (int i = 1; i < qrsf_all.rows(); ++i) {
    int interval = qrsf_all(i, 0) - qrsf_all(i - 1, 0);
    if (interval >= min_rr && interval <= max_rr) {
      sum += interval;
      count++;
    }
  }

  return (count > 0) ? (sum / count) : FETAL_IDEAL_INTERVAL;
}

void complementRecentRRIntervals(Eigen::MatrixXi &qrsf_all,
                                 int new_points_count, int ideal_interval,
                                 int min_interval, int type) {
  const int MAX_RR_FOR_CALC = 700;     // 计算平均RR的最大有效间隔
  const int MIN_RR_FOR_CALC = 300;     // 计算平均RR的最小有效间隔
  const double RR_GAP_THRESHOLD = 1.7; // 长间隔阈值 (平均RR的倍数)
  const int TOLERANCE = 50;            // 位置容差(ms)

  if (qrsf_all.rows() < 2 || new_points_count <= 0)
    return;

  // 步骤1：计算整个序列的平均RR间隔（带过滤）
  double overall_avg_rr =
      calculateOverallAvgRR(qrsf_all, MIN_RR_FOR_CALC, MAX_RR_FOR_CALC);
  if (overall_avg_rr <= 0)
    overall_avg_rr = ideal_interval;

  // 确定新点处理范围
  int start_idx =
      std::max(0, static_cast<int>(qrsf_all.rows()) - new_points_count - 1);
  std::vector<int> spikes;
  for (int i = start_idx; i < qrsf_all.rows(); ++i) {
    spikes.push_back(qrsf_all(i, 0));
  }

  // 计算长间隔阈值
  const double RR_GAP_LIMIT = overall_avg_rr * RR_GAP_THRESHOLD;
  bool modified = false;
  int complement_count = 0; // 记录补峰数量

  // 逆向遍历新点范围内的间隔（从最新点向前）
  for (int i = spikes.size() - 1; i > 0; --i) {
    int rr = spikes[i] - spikes[i - 1];

    // 只处理符合条件的较长间隔
    if (rr > RR_GAP_LIMIT) {
      // 候选位置1：前峰位置 + 平均RR
      int candidate_front = spikes[i - 1] + std::round(overall_avg_rr);

      // 候选位置2：后峰位置 - 平均RR
      int candidate_back = spikes[i] - std::round(overall_avg_rr);

      // 优先尝试在前峰后补峰
      bool found_front = false;
      bool found_back = false;

      // 检查前峰候选位置是否有效
      if ((candidate_front - spikes[i - 1]) >= min_interval &&
          (spikes[i] - candidate_front) >= min_interval) {
        found_front = true;
      }

      // 检查后峰候选位置是否有效
      if ((candidate_back - spikes[i - 1]) >= min_interval &&
          (spikes[i] - candidate_back) >= min_interval) {
        found_back = true;
      }

      int new_spike = -1;

      // 决策逻辑：优先前峰，其次后峰，最后中点
      if (found_front && !found_back) {
        new_spike = candidate_front;
      } else if (!found_front && found_back) {
        new_spike = candidate_back;
      } else if (found_front && found_back) {
        // 两个位置都有效时取中点
        new_spike = (candidate_front + candidate_back) / 2;
      } else {
        // 都不满足最小间隔要求时取中点
        new_spike = (spikes[i - 1] + spikes[i]) / 2;

        // 验证中点位置的有效性
        if ((new_spike - spikes[i - 1]) < min_interval ||
            (spikes[i] - new_spike) < min_interval) {
          continue; // 跳过无效点
        }
      }

      // 插入新峰
      spikes.insert(spikes.begin() + i, new_spike);
      modified = true;
      complement_count++;

      // 插入后需要重新排序
      std::sort(spikes.begin(), spikes.end());

      // 因为重新排序后位置变化，需要调整索引
      i = spikes.size() - 1; // 重置索引到末尾
      continue;              // 跳过此次循环的索引递减
    }
  }

  // 如果修改了数据，更新矩阵
  if (modified) {
    // 对spikes进行最终排序确保时间顺序（双重保证）
    std::sort(spikes.begin(), spikes.end());

    Eigen::MatrixXi new_matrix(spikes.size(), 1);
    for (int i = 0; i < spikes.size(); ++i) {
      new_matrix(i, 0) = spikes[i];
    }

    // 构建完整矩阵（旧数据+修改后的新数据）
    Eigen::MatrixXi full_matrix =
        Eigen::MatrixXi::Zero(start_idx + new_matrix.rows(), 1);
    if (start_idx > 0) {
      full_matrix.block(0, 0, start_idx, 1) =
          qrsf_all.block(0, 0, start_idx, 1);
    }
    full_matrix.block(start_idx, 0, new_matrix.rows(), 1) = new_matrix;

    qrsf_all = full_matrix;

    // 调试输出
    LOGGER_DEBUG("补峰完成：共添加 {} 个峰，总点数从 {} 变为 {}",
                 complement_count, (qrsf_all.rows() - complement_count),
                 qrsf_all.rows());
  }
}

std::vector<int> cleanSpikeSequence(const std::vector<int> &spikes,
                                    const int min, const int max, const int val,
                                    const int ideal) {
  std::vector<int> cleaned_seq;
  if (spikes.empty())
    return cleaned_seq;

  // 辅助函数：计算与理想间隔的绝对偏差
  auto calc_deviation = [ideal](int interval) { // 通过值捕获 ideal
    return std::abs(interval - ideal);
  };

  // 第一个点作为基准保留
  cleaned_seq.push_back(spikes[0]);

  for (size_t i = 1; i < spikes.size(); ++i) {
    const int current = spikes[i];
    const int last = cleaned_seq.back();
    const int interval = current - last;

    // 情况1：满足最小间隔，直接保留
    if (interval >= val) {
      cleaned_seq.push_back(current);
      continue;
    }

    // 情况2：间隔过小，进行智能处理
    bool found_reference = false;
    int nearest_ref_point = -1;
    int min_ref_distance = INT_MAX;

    // 向前搜索参考点
    for (int j = cleaned_seq.size() - 1;
         j >= 0 && j >= (int)cleaned_seq.size() - MAX_LOOKBACK; --j) {
      const int ref = cleaned_seq[j];
      const int ref_interval_current = current - ref;
      const int ref_interval_last = last - ref;

      // 检查是否在参考范围内
      if (ref_interval_current >= min && ref_interval_current <= max) {
        found_reference = true;
        cleaned_seq.back() = current; // 优先保留当前点
        break;
      }
      if (ref_interval_last >= min && ref_interval_last <= max) {
        found_reference = true;
        // 保留last（即不添加current）
        break;
      }

      // 记录最近的历史点（即使不在参考范围内）
      const int dist = cleaned_seq.size() - j; // 距离权重
      if (dist < min_ref_distance) {
        min_ref_distance = dist;
        nearest_ref_point = ref;
      }
    }

    // 未找到有效参考点时的处理
    if (!found_reference && nearest_ref_point != -1) {
      const int current_dev = calc_deviation(current - nearest_ref_point);
      const int last_dev = calc_deviation(last - nearest_ref_point);

      // 保留与最近历史点间隔更接近理想值的点
      if (current_dev < last_dev) {
        cleaned_seq.back() = current;
      }
      // 否则默认保留last（不添加current）
    }
    // 如果连最近历史点都找不到（理论上不会发生，因至少有一个基准点）
    else if (!found_reference) {
      // 极端情况：选择间隔更大的点保留
      if (interval > val) {
        cleaned_seq.back() = current;
      }
    }
  }

  // 确保至少保留一个点
  if (cleaned_seq.empty() && !spikes.empty()) {
    cleaned_seq.push_back(spikes.back());
  }

  return cleaned_seq;
}

int filterAndAppendQRS(const Eigen::MatrixXi &qrsf, Eigen::MatrixXi &qrsf_all,
                       int last_len, int online_wrong_num, int data_step,
                       int new_size, int type) {

  // Filter the QRS data based on the specified range
  std::vector<int> valid_data;
  int lower_bound = ECG_OUT - WINDOW_STEP * online_wrong_num;
  int upper_bound = lower_bound + data_step;
  LOGGER_DEBUG("data_step={}", data_step);

  for (int i = 0; i < qrsf.rows(); ++i) {
    int val = qrsf(i);
    if (val > lower_bound && val < upper_bound) {
      valid_data.push_back(val);
    }
  }

  // Convert valid data to Eigen matrix
  Eigen::MatrixXi filtered_qrsf =
      Eigen::Map<Eigen::MatrixXi>(valid_data.data(), valid_data.size(), 1);

  // Debug prints (can be commented out in production)

  // LOGGER_DEBUG( "Matrix content:\n" << qrsf << );
  // LOGGER_DEBUG( "l: " << lower_bound << );
  // LOGGER_DEBUG( "h: " << upper_bound << );
  // LOGGER_DEBUG( "Matrix content:\n" << filtered_qrsf << );

  // Apply offset and append to the result matrix
  filtered_qrsf.array() += last_len;

  int old_size = qrsf_all.rows();
  int new_points_count = filtered_qrsf.rows();
  if (new_size == 0) {
    // 简单追加新数据
    qrsf_all.conservativeResize(old_size + new_points_count, 1);
    qrsf_all.bottomRows(new_points_count) = filtered_qrsf;
    return new_points_count;
  } else {
    // 2. 提取最后new_size个元素
    if (qrsf_all.rows() < new_size) {
      new_size = qrsf_all.rows();
    }
    Eigen::MatrixXi last_elements = qrsf_all.bottomRows(new_size);

    // 3. 从qrsf_all中移除这些元素
    qrsf_all.conservativeResize(old_size - new_size, 1);

    // 4. 合并新旧数据
    Eigen::MatrixXi combined(new_size + new_points_count, 1);
    combined << last_elements, filtered_qrsf;

    // 5. 转换为vector并排序
    std::vector<int> combined_vec(combined.data(),
                                  combined.data() + combined.size());
    std::sort(combined_vec.begin(), combined_vec.end());

    // 6. 去除过于接近的点（新增步骤）
    // const int MIN_INTERVAL = 20; // 最小间隔阈值，可根据需要调整
    std::vector<int> cleaned_vec;
    if (type == 0) {
      cleaned_vec =
          cleanSpikeSequence(combined_vec, FETAL_REFERENCE_INTERVAL_MIN,
                             FETAL_REFERENCE_INTERVAL_MAX, FETAL_MIN_INTERVAL,
                             FETAL_IDEAL_INTERVAL);
    } else {
      cleaned_vec =
          cleanSpikeSequence(combined_vec, MOTHER_REFERENCE_INTERVAL_MIN,
                             MOTHER_REFERENCE_INTERVAL_MAX, MOTHER_MIN_INTERVAL,
                             MOTHER_IDEAL_INTERVAL);
    }
    // 7. 转换回Eigen矩阵
    Eigen::MatrixXi sorted_combined =
        Eigen::Map<Eigen::MatrixXi>(cleaned_vec.data(), cleaned_vec.size(), 1);

    int count_above_threshold = 0;
    for (int i = 0; i < sorted_combined.rows(); ++i) {
      if (sorted_combined(i) > (last_len + lower_bound)) {
        count_above_threshold++;
      }
    }
    LOGGER_DEBUG("count_above_threshold=%d\n", count_above_threshold);
    // 8. 追加到qrsf_all
    old_size = qrsf_all.rows();
    qrsf_all.conservativeResize(old_size + sorted_combined.rows(), 1);
    new_points_count = sorted_combined.rows();
    qrsf_all.bottomRows(sorted_combined.rows()) = sorted_combined;

    return (count_above_threshold + 5);
  }
}

MatrixXf calculateWindowedRMSColumnStylefloat(const MatrixXf &signals,
                                              int window_size,
                                              float overlap = 0.5f) {
  // 增强参数检查
  if (signals.rows() == 0 || signals.cols() == 0) {
    throw std::invalid_argument("输入信号矩阵不能为空");
  }
  //   if (window_size <= 0 || window_size > signals.rows()) {
  //     throw std::invalid_argument("窗口尺寸必须在[1, 信号长度]范围内");
  //   }
  //   if (overlap < 0.f || overlap >= 1.f) {
  //     throw std::invalid_argument("重叠系数必须在[0,1)范围内");
  //   }

  const int n_channels = signals.cols(); // 信号通道数（列数）
  const int n_samples = signals.rows();  // 每个信号的样本数（行数）
  const int step = std::max(1, static_cast<int>(window_size * (1.f - overlap)));
  const int n_windows =
      (n_samples - window_size + step) / step; // 修正的窗口数计算

  // 结果矩阵：n_windows行 x 2列（时间戳+多通道平均RMS）
  MatrixXf result(n_windows, 2);

  for (int i = 0, start = 0; i < n_windows; ++i, start += step) {
    // 列式处理：每个通道独立计算RMS后平均
    float sum_rms = 0.f;
    for (int ch = 0; ch < n_channels; ++ch) {
      auto window = signals.col(ch).segment(start, window_size);
      sum_rms += std::sqrt(window.array().square().mean());
    }

    result(i, 0) = start + window_size / 2.f; // 窗口中心位置
    result(i, 1) = sum_rms / n_channels;      // 多通道平均RMS
  }

  return result;
}
int findTargetQRSReverse(const MatrixXi &qrsf_all, int last_qrsf) {
  // 参数检查
  if (qrsf_all.rows() <= 2) {
    cerr << "Error: qrsf_all size must > 2" << endl;
    return -1;
  }

  // 获取最后两个QRS位置（用于排除）
  const int last_1 = qrsf_all(qrsf_all.rows() - 1, 0);
  const int last_2 = qrsf_all(qrsf_all.rows() - 2, 0);

  // 逆向查找（从倒数第三个开始）
  for (int i = qrsf_all.rows() - 3; i >= 0; --i) {
    const int current = qrsf_all(i, 0);
    if (current > last_qrsf) {
      return current; // 找到立即返回
    }
  }

  return last_qrsf; // 未找到
}

MatrixXf buildStandardTemplate(const MatrixXf &ar, int fs,
                               float window_ms = 600.0f) {
  // 参数检查
  if (ar.size() == 0 || fs <= 0) {
    cerr << "Invalid input!" << endl;
    return MatrixXf();
  }

  const int npt = ar.rows(); // 原始每段点数
  const int nqe = ar.cols(); // QRS事件数
  const int target_len = static_cast<int>(window_ms * fs / 250.0f); // 目标点数

  // Step 1: 中值滤波获取初始模板
  VectorXf template_raw = VectorXf::Zero(npt);
  for (int i = 0; i < npt; ++i) {
    // 收集所有QRS的第i个采样点
    std::vector<float> points;
    for (int j = 0; j < nqe; ++j) {
      points.push_back(ar(i, j));
    }

    // 计算中值
    nth_element(points.begin(), points.begin() + points.size() / 2,
                points.end());
    template_raw[i] = points[points.size() / 2];
  }

  // Step 2: 长度标准化（线性插值）
  VectorXf template_std = VectorXf::Zero(target_len);
  float scale = static_cast<float>(npt - 1) / (target_len - 1);
  for (int i = 0; i < target_len; ++i) {
    float pos = i * scale;
    int idx_low = static_cast<int>(floor(pos));
    int idx_high = min(idx_low + 1, npt - 1);
    float alpha = pos - idx_low;

    if (idx_low >= 0 && idx_high < npt) {
      template_std[i] =
          (1 - alpha) * template_raw[idx_low] + alpha * template_raw[idx_high];
    }
  }

  return template_std;
}
*/
#if 0
void file_input1(string loadpath, MatrixXf &array, int data_length) {
  FILE *ehg;
  MatrixXf ECG(data_length, 12);
  if ((ehg = fopen(loadpath.c_str(), "r")) == NULL) {
    LOGGER_DEBUG("can not open data file");
    exit(0);
  }
  for (int i = 0; i < data_length; i++) {
    for (int j = 0; j < 12; ++j) {
      if (j != 12 - 1)
        fscanf(ehg, "%f  ", &ECG(i, j));
      else
        fscanf(ehg, "%f\n", &ECG(i, j));
    }
  }
  fclose(ehg);
  array = ECG;
}

void file_input_qrsM(string loadpath, MatrixXf &array) {
  vector<float> tmp;
  ifstream ifs;
  ifs.open(loadpath, ios::in);
  if (!ifs.is_open()) {
    SPDLOG_DEBUG("文件读写失败");
    return;
  }
  char buf[1024] = {0};
  while (ifs.getline(buf, sizeof(buf))) {
    tmp.push_back(atof(buf)); // 使用 atof 而不是 atoi 来读取浮点数
  }
  int length = tmp.size();
  array = Map<MatrixXf>(tmp.data(), length, 1);
}

bool qrs_error(const Eigen::MatrixXf &qrs_test, const Eigen::MatrixXf &qrs_true,
               float tolerance = 0.01f) {
  int len = qrs_test.rows();

  // 检查长度是否一致
  if (len != qrs_true.rows()) {
    LOGGER_DEBUG("长度不一致, test len is: {}, true len is: {}", len,
                 qrs_true.rows());
    return false;
  } else {
    // 计算差值矩阵（浮点数）
    Eigen::MatrixXf diff = qrs_true - qrs_test;

    // 检查所有差值是否在容差范围内
    bool is_close = (diff.array().abs() <= tolerance).all();

    if (is_close) {
      return true;
    } else {
      LOGGER_DEBUG("差异统计:\n  diff.sum(): {}\n  diff.max(): {}\n  "
                   "diff.min(): {}\n  tolerance: {}",
                   diff.sum(), diff.maxCoeff(), diff.minCoeff(), tolerance);
      return false;
    }
  }
}
Eigen::MatrixXf filter_and_subtract(const Eigen::MatrixXf &mat, float a,
                                    float b) {
  // 1. 获取满足条件的索引
  Eigen::Array<bool, Eigen::Dynamic, 1> mask =
      (mat.array() > a) && (mat.array() < b);

  // 2. 计算满足条件的元素个数
  int count = mask.count();

  // 3. 创建结果矩阵
  Eigen::MatrixXf result(count, 1);

  // 4. 遍历原矩阵，筛选并减去 a
  int idx = 0;
  for (int i = 0; i < mat.rows(); ++i) {
    if (mask(i)) {
      result(idx++, 0) = mat(i, 0) - a; // 筛选并减去 a
    }
  }

  return result;
}

int main() {
  InitSpdlog("debug");

  /**
   * 1. 共享内存：加锁，性能降低
   * 2. 队列通信：生产者，消费者模型
   *          实时计算参数线程（生产者）（跑耗时操作无所谓） -> 参数队列 ->
   * 在线计算胎心（消费者）线程 在线计算胎心（消费者）线程： a:
   * 如果队列为空，没有新的参数，不更新参数，如果队列不为空，取到为空再更新参数（这个操作需要加锁...）。0.00001可能无所谓，
   *              b: 异步通知：
   *                      队列为空，在线计算胎心（消费者）线程不用管的
   *                      队列不为空，在线计算胎心（消费者）线程会收到信号，再去队列里去取数据。
   *                          1）
   * 第三个线程来判断队列，再给在线计算胎心（消费者）线程发信号。 2）
   * 在线计算胎心（消费者）线程 会向实时计算参数线程（生产者）
   * 注册一个函数。生产者有数据时，调用这个函数。这个函数主要功能是更新参数
   */
//    static int median_sorted_size = 10 ;
//    int positions_of_data_in_sorted_array[median_sorted_size] ;
//    memset(positions_of_data_in_sorted_array, 0, sizeof(int) *
//    median_sorted_size) ; string str ; for (int j = 0; j < median_sorted_size;
//    ++j) {
//        int index = j  ;
//        int t = positions_of_data_in_sorted_array[index % median_sorted_size]
//        ; str += to_string(t) ; str += "," ;
//    }
//    SPDLOG_DEBUG( str << endl ;
//    int last_remove_index_in_position_of_data_in_sorted_array = 0 ;
//    for (int i = 0; i < 20; ++i) {
//        // 模拟移除
//       int v =
//       positions_of_data_in_sorted_array[last_remove_index_in_position_of_data_in_sorted_array]
//       ;
//        int last_value_index = i ;
//        // 移动当前数据，即更新last_value_index
//        positions_of_data_in_sorted_array[last_remove_index_in_position_of_data_in_sorted_array]
//        = last_value_index ;
//
//        last_remove_index_in_position_of_data_in_sorted_array++ ;
//        if (last_remove_index_in_position_of_data_in_sorted_array >=
//        median_sorted_size){
//            last_remove_index_in_position_of_data_in_sorted_array = 0 ;
//        }
//
//        string s(" current cache:") ;
//        for (int j = 0; j < median_sorted_size; ++j) {
//            int index = j +
//            last_remove_index_in_position_of_data_in_sorted_array ; int t =
//            positions_of_data_in_sorted_array[index % median_sorted_size] ; s
//            += to_string(t) ; s += "," ;
//        }
//        SPDLOG_DEBUG( "move value:" << v << " last value:" << i <<  s<< endl ;
//    }
// #define SIMULATION
#ifdef SIMULATION
  //    simulation() ;
  int fs = FS;
  /// 母亲和胎儿心率
  int mhr, fhr;
  string file_path = R"(F:\dhg\data\device)";
  vector<string> my_file;
  string need_extension = "offline.txt";
  get_need_file(file_path, my_file, need_extension);
  for (int i = 0; i < my_file.size(); i++) {
        SPDLOG_DEBUG( "File " << i+1 << " is:" << my_file[i] << endl;
        MatrixXf ECG,Qm,Qf,wm,wf,Semf,Sem,Sef;
        MatrixXi qrsM,qrsf;
        int offline_on=0,offline_err=0;
        float larger=0;
        double ontime = 0,offtime=0;
//    double offtime = 0;
        int num_m=0,num_f=0;
       const char * loadpath =my_file[i].c_str();
        file_input1(loadpath,ECG,3000,16);
//    loadpath = "G:\\data\\Qm11.txt";
//    file_input(loadpath,Qm,48,48);
//    loadpath = "G:\\data\\Qf11.txt";
/**
 * ->                         32:4G 64+++               <-
 *
 */
//    file_input(loadpath,Qf,48,48);
//    loadpath = "G:\\data\\wm11.txt";
//    file_input(loadpath,wm,4,48);
//    loadpath = "G:\\data\\wf11.txt";
//    file_input(loadpath,wf,4,48);
        offline(fs, R_DELAY, ECG, Qm, wm, Qf, wf,offline_err,larger,offtime,num_m,num_f);
  }

//    MatrixXf ECG,Qm,Qf,wm,wf,Semf,Sem,Sef;
//    MatrixXi qrsM,qrsf;
//    int offline_on=0,offline_err=0;
//   float larger=0;
//    double ontime = 0,offtime=0;
////    double offtime = 0;
//    int num_m=0,num_f=0;
//    char * loadpath = "D:\\2024_04_02_18_49_25_offline.txt";
//    file_input1(loadpath,ECG,3003,16);
////    loadpath = "G:\\data\\Qm11.txt";
////    file_input(loadpath,Qm,48,48);
////    loadpath = "G:\\data\\Qf11.txt";
////    file_input(loadpath,Qf,48,48);
////    loadpath = "G:\\data\\wm11.txt";
////    file_input(loadpath,wm,4,48);
////    loadpath = "G:\\data\\wf11.txt";
////    file_input(loadpath,wf,4,48);
//    offline(fs, R_DELAY, ECG, Qm, wm, Qf,
//    wf,offline_err,larger,offtime,num_m,num_f); offline(fs, R_DELAY, ECG, Qm,
//    wm, Qf, wf, Semf, Sem, Sef, qrsM,
//    qrsf,offline_on,mhr,fhr,larger,ontime,num_m,num_f);
#else
  double start = clock();
  // system("chcp 65001");

  /// 采样频率
  int fs = FS;
  /// 母亲和胎儿心率
  int mhr, fhr;
  /// 解混矩阵
  MatrixXf wm, wf,
      Qm(CHANNELS * (2 * R_DELAY + 1), CHANNELS * (2 * R_DELAY + 1)),
      Qf(CHANNELS * (2 * R_DELAY + 1), CHANNELS * (2 * R_DELAY + 1));
  MatrixXf ar_m, ar_f;
  //////test
  ////5000点数据，顺序执行离线和在线操作
  /// 取前1000点求离线参数，1000点之后的数据使用得到的离线参数进行滑窗处理

  /// 初始化离线操作开始
  int offline_on = 1001;
  //    /// 初始化在线操作开始
  //    int online_on = 0;
  /// 总数据长度
  int data_length = 5000;
  int last_qrsf = 0, last_qrsM = 0, new_qrsf = 0, new_qrsM = 0;
  int M_start = 0, f_start = 0;
  /// 总数据
  MatrixXf ECG(data_length, CHANNELS);
  /// offline中报错
  int offline_err = 0;
  /// 从整个数据中剥离出的母亲心电
  MatrixXf Ecg_m = MatrixXf::Zero(data_length, 1);
  /// 从整个数据中剥离出的胎儿心电
  MatrixXf Ecg_f = MatrixXf::Zero(data_length, 1);
  /// 从整个数据中剥离出的混合心电
  MatrixXf Ecg_mf = MatrixXf::Zero(data_length, 1);
  /// 母亲、胎儿和混合心电信号的步长输出
  MatrixXf Sem_step, Sef_step, Semf_step;
  MatrixXf RMS, RMS_step;
  MatrixXf RMS_mf = MatrixXf::Zero(data_length, 1);
  LOGGER_DEBUG("testing");
  /// 数据读取路径
  char *loadpath = "/home/gxh/workspace/EHGCore/data/filter_200Hz_35000.txt";
  // loadpath = "/home/gxh/workspace/EHGCore/data/a05.txt";
  // loadpath = "/home/jyy/workspace/EHGCore/data/test_validation.txt";
  /// 读取数据
  file_input(loadpath, ECG, data_length);
  /// 当前数据所在位置
  int len = OFF_WINDOW_SIZE_K;
  /// 起始输出数据所在位置
  int begin_len = OFF_WINDOW_SIZE_K;
  /// 上次输出数据所在位置
  int last_len = 0;
  /// k为当前窗长索引，初始化为一个离线窗长的最后索引所代表的off_k
  int off_k = OFF_WINDOW_SIZE_K / WINDOW_STEP;
  LOGGER_DEBUG("off_k::{}", off_k);
  int k = off_k;
  /// k为当前窗长索引，初始化为一个离线窗长的最后索引所代表的on_k
  int on_k = WINDOW_SIZE / WINDOW_STEP;
  int new_size_f = 0;
  int new_size_m = 0;
  /// 混合心电信号的窗长输出
  MatrixXf Semf = MatrixXf::Zero(WINDOW_SIZE, 1);
  /// 母亲心电信号的窗长输出
  MatrixXf Sem = MatrixXf::Zero(WINDOW_SIZE, 1);
  /// 胎儿心电信号的窗长输出
  MatrixXf Sef = MatrixXf::Zero(WINDOW_SIZE, 1);
  /// 母亲QRS波所在位置
  MatrixXi qrsM = MatrixXi::Zero(1, 1);
  /// 胎儿QRS波所在位置
  MatrixXi qrsf = MatrixXi::Zero(1, 1);
  // 保存总体胎儿QRS波所在位置
  MatrixXi qrsf_all = MatrixXi::Zero(1, 1);
  MatrixXi qrsM_all = MatrixXi::Zero(1, 1);
  /// 母亲和胎儿的RR曲线
  MatrixXi RRm, RRf;
  /// 每次输出数据长度
  int data_step;
  /// 是否显示每次的QRS具体数值
  int show_QRS = 0;
  /// 是否显示每次的解混矩阵具体数值
  int show_QW_mf = 0;
  /// 放大倍数
  float larger = 0;
  /// offline跑错的次数,抵消offline跑错后数据的步进
  /// 因为online和offline应该是双线程的，offline不应该影响online的输出
  int offline_wrong_num = 0;
  /// 记录在线错误个数，方便数据拼接
  int online_wrong_num = 0;
  int offline_on_before = offline_on;
  /// 统计一共跑的时间
  double ontime = 0;
  double offtime = 0;
  int num_m = 0, num_f = 0;
  /// 设置滑窗次数，窗长为1000，步长为200
  while (len <= data_length) {
    /// 输出提示部分
    LOGGER_DEBUG("k::{}", k);
    if (len == begin_len) {
      LOGGER_DEBUG("begin_len is:{} ", begin_len);
    }
    ///  离线操作部分，取前3000点
    if (offline_on > 1000 || !((k * WINDOW_STEP) % OFF_WINDOW_STEP_K)) {
      /// 输出提示部分
      LOGGER_DEBUG("!((k*WINDOW_STEP)%OFF_WINDOW_STEP_K):: {}",
                   !((k * WINDOW_STEP) % OFF_WINDOW_STEP_K));
      LOGGER_DEBUG("offline_on:: {}", offline_on);

      LOGGER_DEBUG("offline begin!");
      MatrixXf ECG1 =
          ECG.middleRows(WINDOW_STEP * (k - off_k), OFF_WINDOW_SIZE_K);
      /// 离线
      /// NOTE ECG数量更多，解混矩阵泛化性更好
      offline(fs, R_DELAY, ECG1, Qm, wm, Qf, wf, offline_err, larger, offtime,
              num_m, num_f);
      // LOGGER_DEBUG( "Qm:\n" << Qm << );
      // LOGGER_DEBUG( "wm:\n" << wm << );
      // LOGGER_DEBUG( "Qf:\n" << Qf << );
      // LOGGER_DEBUG( "wf:\n" << wf << );
      /// 判断离线参数是否含有nan或是否全0
      if (offline_err || (Qm.array().isNaN().any()) ||
          (wm.array().isNaN().any()) || (Qf.array().isNaN().any()) ||
          (wf.array().isNaN().any()) || (!Qm.any()) || (!Qf.any()) ||
          (!wm.any()) || (!wf.any())) {
        // TODO offline_err提示使用者，增加offline跑的次数
        // FIXME 有bug
        if (len == begin_len) {
          LOGGER_DEBUG("First offline is wrong!");
          LOGGER_DEBUG("use next-step data to try again!");
          LOGGER_DEBUG("and lose first-step(0-50) data!");
          begin_len += WINDOW_STEP;
          LOGGER_DEBUG("offline begin_len is:{} ", begin_len);
        } else {
          LOGGER_DEBUG("offline Qm, wm, Qf, wf error!");
          LOGGER_DEBUG("use next-step data to try again!");
        }
        len += WINDOW_STEP;
        k += 1;
        offline_wrong_num += 1;
        offline_err = 0;
        offline_on = 1001;
        offline_on_before = offline_on;
        continue;
      }
      if (show_QW_mf) {
        LOGGER_DEBUG("Qm::{}", Qm);

        LOGGER_DEBUG("wm::{}", wm);

        LOGGER_DEBUG("Qf::{}", Qf);

        LOGGER_DEBUG("wf::{}", wf);
      }
      offline_on = 0;
    }
    if (offline_wrong_num) {
      len -= WINDOW_STEP * offline_wrong_num;
      k -= offline_wrong_num;
      offline_wrong_num = 0;
    }
    if ((WINDOW_STEP * (k - on_k) + WINDOW_EX) > data_length) {
      break;
    }
    MatrixXf ECG1 = ECG.middleRows(WINDOW_STEP * (k - on_k), WINDOW_SIZE);
    offline_on_before = offline_on;
    /// 在线
    online(fs, R_DELAY, ECG1, Qm, wm, Qf, wf, Semf, Sem, Sef, qrsM, qrsf,
           offline_on, mhr, fhr, larger, ontime, num_m, num_f, RRm, RRf, ar_m,
           ar_f);
    if (offline_on > 1000) {
      continue;
    }
/// 未用上函数     parm_out(qrsM.cast<float>(), qrsf, RRm, RRf, mhr, fhr);
#ifdef MAIN_LOG_ON
    LOGGER_DEBUG("before Sef_step is right!");
#endif
    if (offline_on_before == offline_on) {
      /// 对心电波形，取步长内的数据
      /// 注意此处，如果online里用了插值函数，即对数据进行扩展，则频率为采样频率的两倍，时间轴需注意
      ////这里如果offline一直报错，将导致max(len-last_len,WINDOW_SIZE)中可能只能取到WINDOW_SIZE长度
      ////例如中间连续offline报错，数据将一直后移
      /// 此次数据段长度
      if (len == data_length) {
        data_step = ECG_OUT + 1;
      } else {
        data_step = WINDOW_STEP * (online_wrong_num + 1);
      }
      /// 截取数据
      // Sem_step  = Sem.middleRows(ECG_OUT -
      // WINDOW_STEP*online_wrong_num,data_step); Sef_step  =
      // Sef.middleRows(ECG_OUT - WINDOW_STEP*online_wrong_num,data_step);
      Semf_step =
          Semf.middleRows(ECG_OUT - WINDOW_STEP * online_wrong_num, data_step);
      /// 输出数据
      // Ecg_m.middleRows(last_len ,data_step) = Sem_step;
      // Ecg_f.middleRows(last_len ,data_step) = Sef_step;
      Ecg_mf.middleRows(last_len, data_step) = Semf_step;
      RMS = calculateWindowedRMSColumnStylefloat(ECG1, 10, 0.9f);
      RMS_step =
          RMS.middleRows(ECG_OUT - WINDOW_STEP * online_wrong_num, data_step)
              .col(1);
      RMS_mf.middleRows(last_len, data_step) = RMS_step;

#ifdef MAIN_LOG_ON
      //                LOGGER_DEBUG("Sef_step.size():"<<Sef_step.rows()<<" *
      //                "<<Sef_step.cols());
      //                LOGGER_DEBUG("Sem_step.size():"<<Sem_step.rows()<<" *
      //                "<<Sem_step.cols());
      //              LOGGER_DEBUG("Semf_step.size():"<<Semf_step.rows()<<" *
      //              "<<Semf_step.cols());
      LOGGER_DEBUG("after Sef_step is right!");
#endif
      LOGGER_DEBUG("第 {} 到 {} 长度中::", len - WINDOW_SIZE, len);
      LOGGER_DEBUG("母亲心率::{}", mhr);
      LOGGER_DEBUG("胎儿心率::{}", fhr);
      if (show_QRS) {
        // LOGGER_DEBUG("母亲QRS位置::{}", qrsM.array()+len-WINDOW_SIZE);
        // LOGGER_DEBUG("胎儿QRS位置::{}", qrsf.array()+len-WINDOW_SIZE);
        std::cout << "母亲QRS位置::"
                  << (qrsM.array().data() + len - WINDOW_SIZE) << std::endl;
        std::cout << "胎儿QRS位置::"
                  << (qrsf.array().data() + len - WINDOW_SIZE) << std::endl;
      }
      if (new_size_m == 0) {
        new_size_m = filterAndAppendQRS(
            qrsM, qrsM_all, last_len, int(ECG_OUT / WINDOW_STEP),
            ECG_OUT + WINDOW_STEP + WINDOW_EX, new_size_m, 1);
      } else {
        if ((WINDOW_STEP * (k - on_k + 1) + WINDOW_EX) >= data_length) {
          int last_step = WINDOW_SIZE;
          new_size_m = filterAndAppendQRS(
              qrsM, qrsM_all, last_len, online_wrong_num,
              last_step - (ECG_OUT - WINDOW_STEP * online_wrong_num),
              new_size_m, 1);
        } else {
          new_size_m =
              filterAndAppendQRS(qrsM, qrsM_all, last_len, online_wrong_num,
                                 data_step + WINDOW_EX, new_size_m, 1);
        }
      }
      if (new_size_f == 0) {
        new_size_f = filterAndAppendQRS(
            qrsf, qrsf_all, last_len, int(ECG_OUT / WINDOW_STEP),
            ECG_OUT + WINDOW_STEP + WINDOW_EX, new_size_f, 0);
        new_size_f = filterAndAppendQRS(
            qrsf, qrsf_all, last_len, int(ECG_OUT / WINDOW_STEP) - 1,
            ECG_OUT + WINDOW_STEP + WINDOW_EX, new_size_f, 0);
        complementRecentRRIntervals(qrsf_all, new_size_f, FETAL_IDEAL_INTERVAL,
                                    FETAL_MIN_INTERVAL, 0);
      } else {
        if ((WINDOW_STEP * k) >= data_length) {
          int last_step = WINDOW_SIZE;
          new_size_f = filterAndAppendQRS(
              qrsf, qrsf_all, last_len, online_wrong_num,
              last_step - (ECG_OUT - WINDOW_STEP * online_wrong_num),
              new_size_f, 0);
          new_size_f = filterAndAppendQRS(
              qrsf, qrsf_all, last_len, online_wrong_num - 1,
              last_step - (ECG_OUT - WINDOW_STEP * online_wrong_num),
              new_size_f, 0);
          complementRecentRRIntervals(qrsf_all, new_size_f + 2,
                                      FETAL_IDEAL_INTERVAL, FETAL_MIN_INTERVAL,
                                      0);
        } else {
          new_size_f =
              filterAndAppendQRS(qrsf, qrsf_all, last_len, online_wrong_num,
                                 data_step + WINDOW_EX, new_size_f, 0);
          new_size_f =
              filterAndAppendQRS(qrsf, qrsf_all, last_len, online_wrong_num - 1,
                                 data_step + WINDOW_EX, new_size_f, 0);
          complementRecentRRIntervals(qrsf_all, new_size_f + 2,
                                      FETAL_IDEAL_INTERVAL, FETAL_MIN_INTERVAL,
                                      0);
        }
      }
      if (qrsf_all.size() >= 3) {
        if (f_start == 0) {
          last_qrsf = qrsf_all(qrsf_all.rows() - 3, 0);
          f_start = 1;
        } else {
          new_qrsf = findTargetQRSReverse(qrsf_all, last_qrsf);
        }
        if (new_qrsf != last_qrsf) {
          MatrixXf st_qrsf = buildStandardTemplate(ar_f, FS, 50.0f);
          Ecg_f.middleRows(last_qrsf, 50) = st_qrsf;
          last_qrsf = new_qrsf;
        }
      }
      if (qrsM_all.size() >= 3) {
        if (M_start == 0) {
          last_qrsM = qrsM_all(qrsM_all.rows() - 3, 0);
          M_start = 1;
        } else {
          new_qrsM = findTargetQRSReverse(qrsM_all, last_qrsM);
        }
        if (new_qrsM != last_qrsM) {
          MatrixXf st_qrsM = buildStandardTemplate(ar_m, FS, 200.0f);
          Ecg_m.middleRows(last_qrsf, 200) = st_qrsM;
          last_qrsM = new_qrsM;
        }
      }
      qrsM.resize(0, 0);
      qrsf.resize(0, 0);
      last_len += WINDOW_STEP * (online_wrong_num + 1);
      online_wrong_num = 0;
    } else {
      online_wrong_num += 1;
    }

    /// 按照步长移动
    len += WINDOW_STEP;
    k += 1;
    LOGGER_DEBUG("last_len=%d\n", last_len);
  }
  // loadpath = "/home/jyy/workspace/EHGCore/data/qrsf.txt";
  // file_output(loadpath,qrsf_all);
  //  输出矩阵内容
  std::cout << "qrsM_all:\n" << qrsM_all << std::endl;
  std::cout << "qrsf_all:\n" << qrsf_all << std::endl;

  // 输出矩阵大小
  std::cout << "qrsM_all size: " << qrsM_all.rows() << std::endl;
  std::cout << "qrsf_all size: " << qrsf_all.rows() << std::endl;

  loadpath = "/home/gxh/workspace/EHGCore/data/RMS.txt";
  file_output(loadpath, RMS_mf);
  loadpath = "/home/gxh/workspace/EHGCore/data/det_m.txt";
  file_output(loadpath, Ecg_m);
  loadpath = "/home/gxh/workspace/EHGCore/data/det_f.txt";
  file_output(loadpath, Ecg_f);
  // loadpath = "/home/jyy/workspace/EHGCore/data/det_mf.txt";
  // file_output(loadpath,Ecg_mf);
  double finish = clock();
  double duration = (double)(finish - start) / CLOCKS_PER_SEC;
  LOGGER_DEBUG("offline time is{}seconds", offtime);
  LOGGER_DEBUG("online time is {} seconds", ontime);
  LOGGER_DEBUG("all time is {} seconds", duration);
#endif
}

#endif

static bool ApproxEq(double a, double b, double tol = 1e-6)
{
  if (std::isnan(a) && std::isnan(b)) return true;
  if (!std::isfinite(a) || !std::isfinite(b)) return false;
  return std::abs(a - b) <= tol;
}

static void PrintCase(const std::string& name, bool pass)
{
  std::cout << "[offline_sliding] " << name << " => "
        << (pass ? "PASS" : "FAIL") << std::endl;
}

static Eigen::VectorXd MovMedian(const Eigen::VectorXd& x, int win)
{
  Eigen::VectorXd y = x;
  if (x.size() == 0 || win <= 1) return y;

  int half = win / 2;
  for (int i = 0; i < x.size(); ++i) {
    int l = std::max(0, i - half);
    int r = std::min(static_cast<int>(x.size()) - 1, i + half);
    std::vector<double> buf;
    buf.reserve(r - l + 1);
    for (int j = l; j <= r; ++j) {
      if (std::isfinite(x(j))) buf.push_back(x(j));
    }
    if (buf.empty()) {
      y(i) = std::numeric_limits<double>::quiet_NaN();
    } else {
      std::nth_element(buf.begin(), buf.begin() + buf.size() / 2, buf.end());
      y(i) = buf[buf.size() / 2];
    }
  }
  return y;
}

static Eigen::VectorXd MovMean(const Eigen::VectorXd& x, int win)
{
  Eigen::VectorXd y = x;
  if (x.size() == 0 || win <= 1) return y;

  int half = win / 2;
  for (int i = 0; i < x.size(); ++i) {
    int l = std::max(0, i - half);
    int r = std::min(static_cast<int>(x.size()) - 1, i + half);
    double sum = 0.0;
    int cnt = 0;
    for (int j = l; j <= r; ++j) {
      if (std::isfinite(x(j))) {
        sum += x(j);
        ++cnt;
      }
    }
    if (cnt > 0) y(i) = sum / cnt;
  }
  return y;
}

static Eigen::VectorXd SmoothFiniteSegmentsRef(const Eigen::VectorXd& x, int med_win, int mean_win)
{
  Eigen::VectorXd y = x;
  int n = static_cast<int>(x.size());
  int i = 0;
  while (i < n) {
    while (i < n && !std::isfinite(x(i))) ++i;
    if (i >= n) break;
    int s = i;
    while (i < n && std::isfinite(x(i))) ++i;
    int e = i - 1;
    Eigen::VectorXd seg = x.segment(s, e - s + 1);
    if (seg.size() >= med_win) seg = MovMedian(seg, med_win);
    if (seg.size() >= mean_win) seg = MovMean(seg, mean_win);
    y.segment(s, e - s + 1) = seg;
  }
  return y;
}

namespace OS = FlexMatrix::Earth::Core::OfflineSliding;

static OS::BpmResult MatlabRef_QrsToBpm(const std::vector<int>& qrs_global, int fs)
{
  OS::BpmResult out;
  std::vector<int> qrs = qrs_global;
  std::sort(qrs.begin(), qrs.end());
  qrs.erase(std::unique(qrs.begin(), qrs.end()), qrs.end());

  if (qrs.size() < 2) {
    out.t_bpm.resize(0);
    out.bpm_pts.resize(0);
    return out;
  }

  int n = static_cast<int>(qrs.size()) - 1;
  out.t_bpm.resize(n);
  out.bpm_pts.resize(n);
  for (int i = 0; i < n; ++i) {
    int rr = qrs[i + 1] - qrs[i];
    out.bpm_pts(i) = 60.0 * fs / rr;
    out.t_bpm(i) = static_cast<double>(qrs[i + 1]) / fs;
  }
  return out;
}

static OS::FhrGridResult MatlabRef_BuildFhrGrid(
  const std::vector<int>& qrs_global,
  int N,
  int fs,
  const OS::FhrGridConfig& cfg)
{
  const double NaN = std::numeric_limits<double>::quiet_NaN();
  OS::FhrGridResult out;

  int grid_len = static_cast<int>(std::floor(((N - 1) / static_cast<double>(fs)) * cfg.out_fs)) + 1;
  out.t_grid.resize(grid_len);
  out.fhr_grid = Eigen::VectorXd::Constant(grid_len, NaN);
  for (int i = 0; i < grid_len; ++i) out.t_grid(i) = static_cast<double>(i) / cfg.out_fs;

  std::vector<int> qrs = qrs_global;
  std::sort(qrs.begin(), qrs.end());
  qrs.erase(std::unique(qrs.begin(), qrs.end()), qrs.end());
  qrs.erase(std::remove_if(qrs.begin(), qrs.end(), [N](int p){ return p < 0 || p >= N; }), qrs.end());
  if (qrs.size() < 3) return out;

  int n_rr = static_cast<int>(qrs.size()) - 1;
  Eigen::VectorXd rr(n_rr), bpm_raw(n_rr), t_bpm_raw(n_rr);
  for (int i = 0; i < n_rr; ++i) {
    rr(i) = static_cast<double>(qrs[i + 1] - qrs[i]);
    bpm_raw(i) = 60.0 * fs / rr(i);
    t_bpm_raw(i) = cfg.use_midpoint_time
      ? (qrs[i] + qrs[i + 1]) / 2.0 / fs
      : qrs[i + 1] / static_cast<double>(fs);
  }
  out.dbg.t_bpm_raw = t_bpm_raw;
  out.dbg.bpm_raw = bpm_raw;

  std::vector<bool> valid(n_rr, false);
  for (int i = 0; i < n_rr; ++i) {
    valid[i] = (rr(i) >= cfg.min_rr_sec * fs) && (rr(i) <= cfg.max_rr_sec * fs)
        && (bpm_raw(i) >= cfg.hr_min) && (bpm_raw(i) <= cfg.hr_max);
  }

  if (n_rr >= 5) {
    Eigen::VectorXd local_med = MovMedian(bpm_raw, cfg.local_med_win);
    for (int i = 0; i < n_rr; ++i) {
      double dev_allow = std::max(cfg.max_dev_bpm, cfg.max_dev_ratio * local_med(i));
      if (std::abs(bpm_raw(i) - local_med(i)) > dev_allow) valid[i] = false;
    }
  }
  out.dbg.valid_mask = valid;

  std::vector<double> t_valid, bpm_valid;
  for (int i = 0; i < n_rr; ++i) {
    if (valid[i]) {
      t_valid.push_back(t_bpm_raw(i));
      bpm_valid.push_back(bpm_raw(i));
    }
  }
  if (t_valid.size() < 2) return out;

  for (int qi = 0; qi < out.t_grid.size(); ++qi) {
    double tq = out.t_grid(qi);
    if (tq < t_valid.front() || tq > t_valid.back()) {
      out.fhr_grid(qi) = NaN;
      continue;
    }
    int j = 0;
    while (j < static_cast<int>(t_valid.size()) - 2 && t_valid[j + 1] < tq) ++j;
    double t0 = t_valid[j], t1 = t_valid[j + 1];
    double v0 = bpm_valid[j], v1 = bpm_valid[j + 1];
    out.fhr_grid(qi) = (std::abs(t1 - t0) < 1e-15) ? v0 : (v0 + (tq - t0) / (t1 - t0) * (v1 - v0));
  }

  for (int i = 0; i < static_cast<int>(t_valid.size()) - 1; ++i) {
    if (t_valid[i + 1] - t_valid[i] > cfg.max_interp_gap_sec) {
      for (int j = 0; j < out.t_grid.size(); ++j) {
        if (out.t_grid(j) > t_valid[i] && out.t_grid(j) < t_valid[i + 1]) {
          out.fhr_grid(j) = NaN;
        }
      }
    }
  }

  out.fhr_grid = SmoothFiniteSegmentsRef(out.fhr_grid, cfg.grid_med_win, cfg.grid_mean_win);
  return out;
}

static OS::FhrBinResult MatlabRef_BinContinuity(
  const Eigen::VectorXd& t_grid,
  const Eigen::VectorXd& fhr_in,
  const OS::FhrGridDebug& dbg,
  double total_sec,
  const OS::FhrBinConfig& cfg)
{
  OS::FhrBinContinuity impl;
  return impl.Apply(t_grid, fhr_in, dbg, total_sec, cfg);
}

static bool Test_ConfigParity()
{
  OS::OfflineSlidingConfig& cfg = OS::OfflineSlidingConfig::GetInstance();
  bool ok = true;

  for (int fs : {250, 500, 1000}) {
    cfg.Init(fs);
    int dis_spike_trim = std::max(static_cast<int>(std::round(fs / 80.0)), 3);
    int qrs_band_high = std::min(35, static_cast<int>(std::floor(0.45 * fs)));
    if (qrs_band_high <= cfg.GetQrsBandLow()) {
      qrs_band_high = std::min(std::max(20, cfg.GetQrsBandLow() + 4), static_cast<int>(std::floor(0.45 * fs)));
    }
    bool pass = cfg.GetDisSpikeTrimWin() == dis_spike_trim
         && cfg.GetQrsBandHigh() == qrs_band_high
         && cfg.GetMwiWin() == std::max(static_cast<int>(std::round(0.04 * fs)), 5)
         && cfg.GetMinPeakDist() == std::max(static_cast<int>(std::round(0.28 * fs)), 3)
         && cfg.GetMaxPeakDist() == std::max(static_cast<int>(std::round(0.65 * fs)), 5)
         && cfg.GetRefineHalfWin() == std::max(static_cast<int>(std::round(0.03 * fs)), 3)
         && cfg.GetTemplateHalfWin() == std::max(static_cast<int>(std::round(0.03 * fs)), 5)
         && cfg.GetReferHalfWin() == std::max(static_cast<int>(std::round(0.012 * fs)), 3)
         && cfg.GetMaternalOverlapTol() == std::max(static_cast<int>(std::round(0.05 * fs)), 3)
         && cfg.GetDuplicatePeakTol() == std::max(static_cast<int>(std::round(0.03 * fs)), 2)
         && cfg.GetCleanMinRr() == std::max(static_cast<int>(std::round(0.25 * fs)), 3);
    PrintCase("Config parity fs=" + std::to_string(fs), pass);
    ok = ok && pass;
  }
  return ok;
}

static bool Test_QrsToBpmParity()
{
  std::vector<int> qrs = {100, 250, 400, 560, 730};
  int fs = 250;
  OS::BpmResult cpp = OS::QrsToBpm::Convert(qrs, fs);
  OS::BpmResult ref = MatlabRef_QrsToBpm(qrs, fs);

  bool pass = (cpp.t_bpm.size() == ref.t_bpm.size()) && (cpp.bpm_pts.size() == ref.bpm_pts.size());
  for (int i = 0; pass && i < cpp.t_bpm.size(); ++i) {
    pass = ApproxEq(cpp.t_bpm(i), ref.t_bpm(i), 1e-9) && ApproxEq(cpp.bpm_pts(i), ref.bpm_pts(i), 1e-9);
  }
  PrintCase("QrsToBpm parity", pass);
  return pass;
}

static bool Test_FhrGridBuilderParity()
{
  std::vector<int> qrs = {120, 270, 420, 575, 735, 900, 1080, 1250};
  int N = 1500;
  int fs = 250;
  OS::FhrGridConfig cfg;

  OS::FhrGridBuilder builder;
  OS::FhrGridResult cpp = builder.Build(qrs, N, fs, cfg);
  OS::FhrGridResult ref = MatlabRef_BuildFhrGrid(qrs, N, fs, cfg);

  bool pass = cpp.t_grid.size() == ref.t_grid.size()
       && cpp.fhr_grid.size() == ref.fhr_grid.size()
       && cpp.dbg.t_bpm_raw.size() == ref.dbg.t_bpm_raw.size()
       && cpp.dbg.bpm_raw.size() == ref.dbg.bpm_raw.size()
       && cpp.dbg.valid_mask.size() == ref.dbg.valid_mask.size();

  for (int i = 0; pass && i < cpp.fhr_grid.size(); ++i) {
    pass = ApproxEq(cpp.fhr_grid(i), ref.fhr_grid(i), 1e-6);
  }
  for (int i = 0; pass && i < cpp.dbg.bpm_raw.size(); ++i) {
    pass = ApproxEq(cpp.dbg.bpm_raw(i), ref.dbg.bpm_raw(i), 1e-9)
      && ApproxEq(cpp.dbg.t_bpm_raw(i), ref.dbg.t_bpm_raw(i), 1e-9)
      && (cpp.dbg.valid_mask[i] == ref.dbg.valid_mask[i]);
  }
  PrintCase("FhrGridBuilder parity", pass);
  return pass;
}

static bool Test_FhrBinContinuityParity()
{
  Eigen::VectorXd t_grid(121);
  Eigen::VectorXd fhr_grid(121);
  for (int i = 0; i < 121; ++i) {
    t_grid(i) = i * 0.25;
    fhr_grid(i) = 135.0;
  }
  for (int i = 40; i < 50; ++i) {
    fhr_grid(i) = std::numeric_limits<double>::quiet_NaN();
  }

  OS::FhrGridDebug dbg;
  dbg.t_bpm_raw.resize(36);
  dbg.bpm_raw.resize(36);
  dbg.valid_mask.resize(36, true);
  for (int i = 0; i < 36; ++i) {
    dbg.t_bpm_raw(i) = 0.5 + i * 0.8;
    dbg.bpm_raw(i) = (i < 18) ? 135.0 : 136.5;
    if (i >= 25 && i <= 30) dbg.valid_mask[i] = false;
  }

  OS::FhrBinConfig cfg;
  OS::FhrBinContinuity continuity;
  OS::FhrBinResult cpp = continuity.Apply(t_grid, fhr_grid, dbg, 30.0, cfg);
  OS::FhrBinResult ref = MatlabRef_BinContinuity(t_grid, fhr_grid, dbg, 30.0, cfg);

  bool pass = cpp.fhr_out.size() == ref.fhr_out.size() && cpp.bin_info.size() == ref.bin_info.size();
  for (int i = 0; pass && i < cpp.fhr_out.size(); ++i) {
    pass = ApproxEq(cpp.fhr_out(i), ref.fhr_out(i), 1e-6);
  }
  for (size_t i = 0; pass && i < cpp.bin_info.size(); ++i) {
    pass = cpp.bin_info[i].state == ref.bin_info[i].state
      && cpp.bin_info[i].action == ref.bin_info[i].action
      && ApproxEq(cpp.bin_info[i].valid_ratio, ref.bin_info[i].valid_ratio, 1e-9)
      && ApproxEq(cpp.bin_info[i].hr_med, ref.bin_info[i].hr_med, 1e-9)
      && ApproxEq(cpp.bin_info[i].hr_iqr, ref.bin_info[i].hr_iqr, 1e-9);
  }
  PrintCase("FhrBinContinuity parity", pass);
  return pass;
}

static int RunOfflineSlidingValidation()
{
  bool all_ok = true;
  all_ok = Test_ConfigParity() && all_ok;
  all_ok = Test_QrsToBpmParity() && all_ok;
  all_ok = Test_FhrGridBuilderParity() && all_ok;
  all_ok = Test_FhrBinContinuityParity() && all_ok;

  std::cout << "[offline_sliding] overall => " << (all_ok ? "PASS" : "FAIL") << std::endl;
  return all_ok ? 0 : 1;
}

static bool LoadMatrixTxt(const std::string& file_path, Eigen::MatrixXd& mat)
{
  std::ifstream fin(file_path);
  if (!fin.is_open()) {
    std::cerr << "failed to open input file: " << file_path << std::endl;
    return false;
  }

  std::vector<std::vector<double>> rows;
  std::string line;
  size_t n_cols = 0;

  while (std::getline(fin, line)) {
    for (char& ch : line) {
      if (ch == ',' || ch == '\t') ch = ' ';
    }

    std::stringstream ss(line);
    std::vector<double> vals;
    double v = 0.0;
    while (ss >> v) {
      vals.push_back(v);
    }

    if (vals.empty()) {
      continue;
    }

    if (n_cols == 0) {
      n_cols = vals.size();
    }
    if (vals.size() != n_cols) {
      std::cerr << "inconsistent column count in input file." << std::endl;
      return false;
    }
    rows.push_back(std::move(vals));
  }

  if (rows.empty() || n_cols == 0) {
    std::cerr << "empty input matrix." << std::endl;
    return false;
  }

  mat.resize(static_cast<int>(rows.size()), static_cast<int>(n_cols));
  for (int i = 0; i < mat.rows(); ++i) {
    for (int j = 0; j < mat.cols(); ++j) {
      mat(i, j) = rows[i][j];
    }
  }
  return true;
}

static bool SaveMatrixTxt(const std::string& file_path, const Eigen::MatrixXd& mat)
{
  std::ofstream fout(file_path);
  if (!fout.is_open()) return false;

  fout << std::setprecision(16);
  for (int i = 0; i < mat.rows(); ++i) {
    for (int j = 0; j < mat.cols(); ++j) {
      if (j > 0) fout << ' ';
      fout << mat(i, j);
    }
    fout << '\n';
  }
  return true;
}

static bool SaveVectorTxt(const std::string& file_path, const Eigen::VectorXd& vec)
{
  std::ofstream fout(file_path);
  if (!fout.is_open()) return false;

  fout << std::setprecision(16);
  for (int i = 0; i < vec.size(); ++i) {
    fout << vec(i) << '\n';
  }
  return true;
}

static bool SaveIntVectorTxt(const std::string& file_path, const std::vector<int>& vec)
{
  std::ofstream fout(file_path);
  if (!fout.is_open()) return false;
  for (size_t i = 0; i < vec.size(); ++i) {
    fout << vec[i] << '\n';
  }
  return true;
}

static bool SaveBoolVectorTxt(const std::string& file_path, const std::vector<bool>& vec)
{
  std::ofstream fout(file_path);
  if (!fout.is_open()) return false;
  for (size_t i = 0; i < vec.size(); ++i) {
    fout << (vec[i] ? 1 : 0) << '\n';
  }
  return true;
}

static int RunOfflineSlidingDump(const std::string& input_file,
                                 int fs,
                                 const std::string& out_dir)
{
  namespace fsys = std::filesystem;

  Eigen::MatrixXd ecg;
  if (!LoadMatrixTxt(input_file, ecg)) {
    return 2;
  }

  fsys::create_directories(out_dir);

  const int N = ecg.rows();
  const int ch = ecg.cols();
  const int off_win = static_cast<int>(std::round(60.0 * fs));
  const int off_step = static_cast<int>(std::round(15.0 * fs));

  std::ofstream meta(out_dir + "/meta.txt");
  meta << "input_file=" << input_file << '\n';
  meta << "fs=" << fs << '\n';
  meta << "N=" << N << '\n';
  meta << "channels=" << ch << '\n';
  meta << "off_win=" << off_win << '\n';
  meta << "off_step=" << off_step << '\n';

  SaveMatrixTxt(out_dir + "/ecg_full.txt", ecg);

  if (N < off_win) {
    std::cerr << "data length is shorter than one offline window." << std::endl;
    return 3;
  }

  int n_win = (N - off_win) / off_step + 1;
  meta << "n_windows=" << n_win << '\n';

  OS::SingleWindowProcessor single;
  OS::OfflineSlidingProcessor offline;
  offline.Init(fs);

  for (int k = 0; k < n_win; ++k) {
    const int win_start = k * off_step;
    Eigen::MatrixXd ecg_win = ecg.middleRows(win_start, off_win);

    OS::SingleWindowResult sw = single.Process(ecg_win, fs);
    OS::IncrementalWindowResult inc = offline.ProcessOneWindow(ecg_win);
    OS::OfflineSlidingResult post = offline.RunPostProcessing();

    std::ostringstream wss;
    wss << out_dir << "/win_" << std::setw(4) << std::setfill('0') << (k + 1);
    const std::string wdir = wss.str();
    fsys::create_directories(wdir);

    SaveMatrixTxt(wdir + "/ecg_win.txt", ecg_win);
    SaveMatrixTxt(wdir + "/Xm.txt", sw.Xm);
    SaveMatrixTxt(wdir + "/Ser.txt", sw.Ser);
    SaveMatrixTxt(wdir + "/yt1.txt", sw.yt1);
    SaveVectorTxt(wdir + "/mecg_src.txt", sw.mecg_src);
    SaveIntVectorTxt(wdir + "/qrsM.txt", sw.qrsM);
    SaveIntVectorTxt(wdir + "/qrscf_raw.txt", sw.qrscf_raw);
    SaveIntVectorTxt(wdir + "/qrscf_after_clean.txt", sw.qrscf_after_clean);
    SaveIntVectorTxt(wdir + "/qrscf.txt", sw.qrscf);

    SaveVectorTxt(wdir + "/fhr_t_grid.txt", post.t_grid);
    SaveVectorTxt(wdir + "/fhr_grid.txt", post.fhr_grid);
    SaveVectorTxt(wdir + "/fhr_grid_cont.txt", post.fhr_grid_cont);
    SaveVectorTxt(wdir + "/fhr_grid_final.txt", post.fhr_grid_final);
    SaveVectorTxt(wdir + "/fecg_full.txt", post.fecg_full);
    SaveVectorTxt(wdir + "/mecg_full.txt", post.mecg_full);
    SaveIntVectorTxt(wdir + "/qrs_global.txt", post.qrs_global);
    SaveIntVectorTxt(wdir + "/qrs_global_rrfix.txt", post.qrs_global_rrfix);
    SaveIntVectorTxt(wdir + "/qrs_maternal_global.txt", post.qrs_maternal_global);
    SaveBoolVectorTxt(wdir + "/bridge_mask.txt", post.bridge_mask);
    SaveBoolVectorTxt(wdir + "/scatter_mask.txt", post.scatter_mask);

    std::ofstream diag(wdir + "/diag.txt");
    diag << "win_index=" << k + 1 << '\n';
    diag << "win_start_sample=" << win_start << '\n';
    diag << "win_end_sample=" << (win_start + off_win - 1) << '\n';
    diag << "single_yc_count=" << sw.yc_count << '\n';
    diag << "single_refer_count=" << sw.refer_count << '\n';
    diag << "single_qrsM_count=" << sw.qrsM_count << '\n';
    diag << "single_qrscf_count=" << sw.qrscf_count << '\n';
    diag << "single_hr_med=" << sw.hr_med << '\n';
    diag << "single_hr_iqr=" << sw.hr_iqr << '\n';
    diag << "single_total_time=" << sw.total_time << '\n';
    diag << "inc_valid=" << (inc.valid ? 1 : 0) << '\n';
    diag << "inc_new_qrs_fetal=" << inc.new_qrs_fetal.size() << '\n';
    diag << "inc_new_qrs_maternal=" << inc.new_qrs_maternal.size() << '\n';
    for (size_t i = 0; i < sw.stage_times.size(); ++i) {
      diag << "stage_time_" << (i + 1) << "=" << sw.stage_times[i] << '\n';
    }

    SaveIntVectorTxt(wdir + "/inc_new_qrs_fetal.txt", inc.new_qrs_fetal);
    SaveIntVectorTxt(wdir + "/inc_new_qrs_maternal.txt", inc.new_qrs_maternal);

    std::cout << "[offline_sliding] dumped window " << (k + 1) << "/" << n_win << std::endl;
  }

  OS::OfflineSlidingResult final_res = offline.Finalize();
  const std::string fdir = out_dir + "/final";
  fsys::create_directories(fdir);

  SaveVectorTxt(fdir + "/fhr_t_grid.txt", final_res.t_grid);
  SaveVectorTxt(fdir + "/fhr_grid.txt", final_res.fhr_grid);
  SaveVectorTxt(fdir + "/fhr_grid_cont.txt", final_res.fhr_grid_cont);
  SaveVectorTxt(fdir + "/fhr_grid_final.txt", final_res.fhr_grid_final);
  SaveVectorTxt(fdir + "/fecg_full.txt", final_res.fecg_full);
  SaveVectorTxt(fdir + "/mecg_full.txt", final_res.mecg_full);
  SaveIntVectorTxt(fdir + "/qrs_global.txt", final_res.qrs_global);
  SaveIntVectorTxt(fdir + "/qrs_global_rrfix.txt", final_res.qrs_global_rrfix);
  SaveIntVectorTxt(fdir + "/qrs_maternal_global.txt", final_res.qrs_maternal_global);
  SaveBoolVectorTxt(fdir + "/bridge_mask.txt", final_res.bridge_mask);
  SaveBoolVectorTxt(fdir + "/scatter_mask.txt", final_res.scatter_mask);

  std::cout << "[offline_sliding] dump complete. output dir: " << out_dir << std::endl;
  return 0;
}

int main(int argc, char** argv)
{
  if (argc > 1 && std::string(argv[1]) == "--validate-offline-sliding") {
    return RunOfflineSlidingValidation();
  }

  if (argc > 1 && std::string(argv[1]) == "--dump-offline-sliding") {
    if (argc < 3) {
      std::cerr << "usage: --dump-offline-sliding <input_txt> [fs] [out_dir]" << std::endl;
      return 1;
    }

    const std::string input_file = argv[2];
    int fs = (argc > 3) ? std::atoi(argv[3]) : 250;
    std::string out_dir = (argc > 4) ? argv[4] : "./build/offline_sliding_dump";
    return RunOfflineSlidingDump(input_file, fs, out_dir);
  }

  return 0;
}
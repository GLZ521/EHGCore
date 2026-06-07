#include "constant.h"
#include "core/common/logger.h"
#include <Eigen/Dense>
// #include "offline.h"
// #include "online.h"
#include <cstdlib>
#include <fstream>
#include "PostProcessing.h"
#include <iostream>
#include "core/config/EHGCoreConfig.h"
using namespace Eigen;
using namespace std;

 double calculateOverallAvgRR(const Eigen::MatrixXi &qrsf_all, int min_rr , int max_rr ) {   
    min_rr = 60 ;
    max_rr = 140 ;
    // int min_rr = 300;
    // int max_rr = 700;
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
  // const int MAX_RR_FOR_CALC = 700;     // 计算平均RR的最大有效间隔
  // const int MIN_RR_FOR_CALC = 300;     // 计算平均RR的最小有效间隔
  // const double RR_GAP_THRESHOLD = 1.7; // 长间隔阈值 (平均RR的倍数)
  // const int TOLERANCE = 50;            // 位置容差(ms)
   int MAX_RR_FOR_CALC = 140;     // 计算平均RR的最大有效间隔
   int MIN_RR_FOR_CALC = 60;     // 计算平均RR的最小有效间隔
   double RR_GAP_THRESHOLD = 1.7; // 长间隔阈值 (平均RR的倍数)
   int TOLERANCE = 10;            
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
  auto WINDOW_STEP = FlexMatrix::Earth::Core::EHGCoreConfig::GetInstance().GetOnlineAnalysisSingleChannelSignalWindowsSize() ;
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
    LOGGER_DEBUG("count_above_threshold={}\n", count_above_threshold);
    // 8. 追加到qrsf_all
    old_size = qrsf_all.rows();
    qrsf_all.conservativeResize(old_size + sorted_combined.rows(), 1);
    new_points_count = sorted_combined.rows();
    qrsf_all.bottomRows(sorted_combined.rows()) = sorted_combined;

    return (count_above_threshold + 5);
  }
}

int filterAndAppendQRS1(const Eigen::MatrixXi &qrsf, Eigen::MatrixXi &qrsf_all,
                       int last_len, int online_wrong_num, int data_step,
                       int new_size, int type) {

  // Filter the QRS data based on the specified range
  std::vector<int> valid_data;
  auto WINDOW_STEP = FlexMatrix::Earth::Core::EHGCoreConfig::GetInstance().GetOnlineAnalysisSingleChannelSignalWindowsSize() ;
  int lower_bound = ECG_OUT - WINDOW_STEP * online_wrong_num;
  int upper_bound = lower_bound + data_step;
  // LOGGER_DEBUG("data_step={}", data_step);

  for (int i = 0; i < qrsf.rows(); ++i) {
    int val = qrsf(i);
    if (val > lower_bound && val < upper_bound) {
      valid_data.push_back(val);
    }
  }

  // Convert valid data to Eigen matrix
  Eigen::MatrixXi filtered_qrsf =
      Eigen::Map<Eigen::MatrixXi>(valid_data.data(), valid_data.size(), 1);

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

    // 6. 去除过于接近的点（修改部分）
    std::vector<int> cleaned_vec;
    if (!combined_vec.empty()) {
        cleaned_vec.push_back(combined_vec[0]);
        for (size_t i = 1; i < combined_vec.size(); ++i) {
            // 根据类型选择最小间隔
            int min_interval = MIN_INTERVAL;
            
            if (combined_vec[i] - cleaned_vec[i-1] > min_interval) {
                cleaned_vec.push_back(combined_vec[i]);
            }
        }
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
    // LOGGER_DEBUG("count_above_threshold={}\n", count_above_threshold);
    // 8. 追加到qrsf_all
    old_size = qrsf_all.rows();
    qrsf_all.conservativeResize(old_size + sorted_combined.rows(), 1);
    new_points_count = sorted_combined.rows();
    qrsf_all.bottomRows(sorted_combined.rows()) = sorted_combined;

    return (count_above_threshold + 7);
  }
}

MatrixXf calculateWindowedRMSColumnStyleFloat(const MatrixXf &signals,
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
    std::cout << "Error: qrsf_all size must > 2" << std:: endl;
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

MatrixXf buildStandardTemplate(const MatrixXf &ar,
                                      int fs, float window_ms=600.0f ) {
  // 参数检查
  if (ar.size() == 0 || fs <= 0) {
    cerr << "Invalid input!" << endl;
    return MatrixXf();
  }

  const int npt = ar.rows(); // 原始每段点数
  const int nqe = ar.cols(); // QRS事件数
  const int target_len = static_cast<int>(window_ms * fs / 200.0f); // 目标点数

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
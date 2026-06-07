#include "FecgICAm.h"
#include "constant.h"
#include "core/common/logger.h"
#include "core/hr/offline_sliding/NumericTypes.h"

#include <random>
#include <fstream>
#include <iostream>
#include <iomanip>
#include <cstdlib>
#include <filesystem>
#include <string>
#include <cmath>
#include <cstdio>
#include <algorithm>

// ============================================================
// ICA dump utilities
//
// Enable dump:
//   Linux:
//     export EHG_ICA_DUMP=1
//     export EHG_ICA_DUMP_ROOT=/tmp/ehg_ica_dump_case001
//
// z-score mode:
//   default: OFF, closer to MATLAB FecgICAm.m wrapper
//   export EHG_ICA_USE_ZSCORE=1  -> ON, old C++ behavior
//
// dump both modes:
//   export EHG_ICA_DUMP_BOTH_ZSCORE=1
// ============================================================

using namespace OfflineSliding;
namespace {

  int NextIcaCallId()
  {
      static int call_id = 0;
      return call_id++;
  }

  std::string g_ica_context = "default";

  void SetIcaDumpContext(const std::string& context)
  {
      g_ica_context = context;
  }

  std::string GetIcaDumpContext()
  {
      return g_ica_context;
  }

  bool IsEnvEnabled(const char* key)
  {
      const char* v = std::getenv(key);
      return v != nullptr && v[0] != '\0' && v[0] != '0';
  }

  bool IsIcaDumpEnabled()
  {
      return IsEnvEnabled("EHG_ICA_DUMP");
  }

  bool IsZscoreEnabled()
  {
      /*
      * MATLAB FecgICAm.m 中 z-score 代码是注释掉的。
      * 因此默认关闭。
      *
      * 如果要恢复旧 C++ 行为：
      *   export EHG_ICA_USE_ZSCORE=1
      */
      return IsEnvEnabled("EHG_ICA_USE_ZSCORE");
  }

  bool IsDumpBothZscoreEnabled()
  {
      /*
      * 调试用：
      * 同一次运行额外计算另一种 z-score 模式并保存。
      * 注意会增加耗时。
      */
      return IsEnvEnabled("EHG_ICA_DUMP_BOTH_ZSCORE");
  }

  std::string GetIcaDumpRoot()
  {
      const char* p = std::getenv("EHG_ICA_DUMP_ROOT");

      if (p != nullptr && p[0] != '\0') {
          return std::string(p);
      }

      return "/tmp/ehg_ica_dump";
  }

  void EnsureDirIca(const std::string& dir)
  {
      if (!IsIcaDumpEnabled()) {
          return;
      }

      std::error_code ec;
      std::filesystem::create_directories(dir, ec);

      if (ec) {
          std::cerr << "[ICA_DUMP] failed to create dir: "
                    << dir << ", error=" << ec.message() << std::endl;
      }
  }

  void SaveMatrixCsvIca(const MatrixXf& matrix,
                        const std::string& dir,
                        const std::string& name)
  {
      if (!IsIcaDumpEnabled()) {
          return;
      }

      EnsureDirIca(dir);

      const std::string file_path = dir + "/" + name + ".csv";
      std::ofstream file(file_path);

      if (!file.is_open()) {
          std::cerr << "[ICA_DUMP] unable to open file: "
                    << file_path << std::endl;
          return;
      }

      file << std::setprecision(17);

      for (int i = 0; i < matrix.rows(); ++i) {
          for (int j = 0; j < matrix.cols(); ++j) {
              if (j > 0) {
                  file << ",";
              }

              file << matrix(i, j);
          }

          file << "\n";
      }

      file.close();
  }

  void SaveVectorCsvIca(const VectorXf& vector,
                        const std::string& dir,
                        const std::string& name)
  {
      if (!IsIcaDumpEnabled()) {
          return;
      }

      EnsureDirIca(dir);

      const std::string file_path = dir + "/" + name + ".csv";
      std::ofstream file(file_path);

      if (!file.is_open()) {
          std::cerr << "[ICA_DUMP] unable to open file: "
                    << file_path << std::endl;
          return;
      }

      file << std::setprecision(17);

      for (int i = 0; i < vector.size(); ++i) {
          file << vector(i) << "\n";
      }

      file.close();
  }

  void SaveTextIca(const std::string& dir,
                  const std::string& name,
                  const std::string& text)
  {
      if (!IsIcaDumpEnabled()) {
          return;
      }

      EnsureDirIca(dir);

      const std::string file_path = dir + "/" + name + ".txt";
      std::ofstream file(file_path);

      if (!file.is_open()) {
          std::cerr << "[ICA_DUMP] unable to open file: "
                    << file_path << std::endl;
          return;
      }

      file << text;
      file.close();
  }

  std::string MakeContextDir()
  {
      return GetIcaDumpRoot() + "/FecgICAm/" + GetIcaDumpContext();
  }

} // namespace

void SetFpDeIcaDumpContextForDebug(const std::string& context)
{
    SetIcaDumpContext(context);
}

// ============================================================
// Std_col
// 定义一个求矩阵每列标准差的函数，其中A为被求列标准差的矩阵，OutputMatrix为求出的列标准差
// ============================================================

void Std_col(Ref<MatrixXf> A, VectorXf &OutputMatrix) {
  int Rows = A.rows();
  int Cols = A.cols();

  MatrixXf A_ColsMean(1, Cols);
  A_ColsMean = A.colwise().mean();

  MatrixXf A_std1(Rows, Cols);

  for (int i = 0; i < Rows; i++) {
    for (int j = 0; j < Cols; j++) {
      A_std1(i, j) = std::abs(std::pow((A(i, j) - A_ColsMean(0, j)), 2.0));
    }
  }

  VectorXf A_std2(Cols);
  A_std2 = A_std1.colwise().sum();
  A_std2 = A_std2 / static_cast<float>(Rows - 1);
  A_std2 = A_std2.array().sqrt();

  OutputMatrix = A_std2;
}

// ============================================================
// coshFpDeIca
// 第一轮修正：
//   1. numOfIC 不再 static；
//   2. epsilon 不再 static；
//   3. n 每次迭代内清零。
// 其余随机策略仍保持原 C++：只生成一次 w1，各 IC 复用。
// ============================================================

// void coshFpDeIca(const MatrixXf X,
//                  Ref<MatrixXf> ica,
//                  int& cerr,
//                  MatrixXf* W_columns_out,
//                  MatrixXf* W_transpose_out,
//                  MatrixXf* w_init_out) {
//   srand(1);

//   int numVars = X.rows();
//   int numSamples = X.cols();

//   int maxNumIter = 200;
//   int iter = 0;
//   float absCos = 0.0;
//   cerr = 0;

//   // 原来是 static int numOfIC = numVars;
//   // 不能 static，否则 16维/48维多次调用会互相污染。
//   int numOfIC = numVars;

//   // 原来是 static float epsilon = 0.0001;
//   float epsilon = 0.0001f;

//   MatrixXf W = MatrixXf::Zero(numVars, numVars);
//   MatrixXf w(numVars, 1);
//   MatrixXf wOld = MatrixXf::Zero(numVars, 1);
//   MatrixXf w1(numVars, 1);

//   for (int i = 0; i < numVars; ++i) {
//     for (int j = 0; j < numVars; ++j) {
//       W(i, j) = 0.0;
//     }

//     w1(i, 0) =
//         static_cast<float>(rand()) / static_cast<float>(RAND_MAX) - 0.5f;
//   }
//   // 如果外部需要初始权重通过w1出参返回，注意 w1 是所有 IC 复用的随机权重。
//   MatrixXf W_init_columns(numVars, numOfIC);
//   if (w_init_out != nullptr) {
//     *w_init_out = w1;
//   }  

//   float *tanh_dynamic_array = new float[X.cols()];
//   float *tanh2_dynamic_array = new float[X.cols()];

//   for (int ic = 0; ic < numOfIC; ++ic) {
//     /*
//      * 保持原 C++ 行为：
//      * 所有 IC 复用同一个 w1。
//      * 这一步暂不改成 MATLAB 的每个 IC 重新 rand。
//      */
//     w = w1;
//      W_init_columns.col(ic) = w1;

// #ifdef FecgICAmf_LOG_ON
//     LOGGER_DEBUG("random w is：{}", w);
// #endif

//     w = w / w.norm();

//     for (int j = 0; j < numVars; j++) {
//       wOld(j, 0) = 0.0;
//     }

//     iter = 0;

//     for (; iter < maxNumIter + 1; ++iter) {
//       absCos = 0.0;

//       for (int m = 0; m < w.rows(); ++m) {
//         absCos += w(m, 0) * wOld(m, 0);
//       }

//       absCos = std::abs(absCos);

//       if (1.0 - absCos < epsilon) {
//         break;
//       }

//       wOld = w;

//       /*
//        * 第一轮确定性修正：
//        * n 必须每次迭代清零。
//        * MATLAB 每轮都是重新计算 sum(1 - Tanh.^2)。
//        */
//       float n = 0.0;

//       for (int m = 0; m < X.cols(); ++m) {
//         float Tanh_temp = 0.0;

//         for (int k = 0; k < X.rows(); ++k) {
//           Tanh_temp += X(k, m) * w(k, 0);
//         }

//         tanh_dynamic_array[m] = std::tanh(Tanh_temp);
//         tanh2_dynamic_array[m] =
//             1.0 - std::pow(tanh_dynamic_array[m], 2.0);

//         n += tanh2_dynamic_array[m];
//       }

//       for (int m = 0; m < X.rows(); ++m) {
//         float temp = 0.0;

//         for (int k = 0; k < X.cols(); ++k) {
//           temp += X(m, k) * tanh_dynamic_array[k];
//         }

//         w(m, 0) =
//             temp / static_cast<float>(numSamples)
//             - n / static_cast<float>(numSamples) * w(m, 0);
//       }

//       w = w - W * W.transpose() * w;
//       w = w / w.norm();
//     }

//     W.col(ic) = w;

//     if (1.0 - absCos >= epsilon) {
//       cerr = 1;
//     }

//     if (cerr) {
//       LOGGER_DEBUG("Component={}", ic + 1);
//       LOGGER_DEBUG("numIt={}, residual={}", iter + 1, 1.0 - absCos);
//       LOGGER_DEBUG("==> Convergence failure!");
//     }
//   }

//   delete[] tanh_dynamic_array;
//   tanh_dynamic_array = nullptr;

//   delete[] tanh2_dynamic_array;
//   tanh2_dynamic_array = nullptr;

//   if (W.cols() == X.rows()) {
//     const int call_id = NextIcaCallId();

//     const std::string dump_dir =
//         MakeContextDir()
//         + "/coshFpDeIca_call_"
//         + std::to_string(call_id)
//         + "_vars_"
//         + std::to_string(numVars)
//         + "_samples_"
//         + std::to_string(numSamples);

//     MatrixXf Wt = W.transpose();
//     if (W_columns_out != nullptr) {
//       *W_columns_out = W;
//     }

//     if (W_transpose_out != nullptr) {
//       *W_transpose_out = Wt;
//     }

//     SaveMatrixCsvIca(X,
//                     dump_dir,
//                     "input_X_to_cosh");

//     SaveMatrixCsvIca(w1,
//                     dump_dir,
//                     "w_init_shared");

//     SaveMatrixCsvIca(W_init_columns,
//                     dump_dir,
//                     "W_init_columns");

//     SaveMatrixCsvIca(W,
//                     dump_dir,
//                     "W_final_columns");

//     SaveMatrixCsvIca(Wt,
//                     dump_dir,
//                     "w1_return_W_transpose");

//     ica = Wt * X;

//     SaveMatrixCsvIca(ica,
//                     dump_dir,
//                     "ica_output_Se1");

//     std::cerr << "[ICA_DUMP] context=" << GetIcaDumpContext()
//               << ", cosh call_id=" << call_id
//               << ", X=" << X.rows() << "x" << X.cols()
//               << ", W=" << W.rows() << "x" << W.cols()
//               << ", ica=" << ica.rows() << "x" << ica.cols()
//               << ", cerr=" << cerr
//               << ", dir=" << dump_dir
//               << std::endl;
//   } else {
//     LOGGER_DEBUG("维度错误: W.cols()={}, X.rows()={}", W.cols(), X.rows());
//     cerr = 1;
//   }
// }
void coshFpDeIca(const MatrixXf X,
                 Ref<MatrixXf> ica,
                 int& cerr,
                 MatrixXf* W_columns_out,
                 MatrixXf* W_transpose_out,
                 MatrixXf* w_init_out)
{
  srand(1);

  int numVars = X.rows();
  int numSamples = X.cols();

  int maxNumIter = 200;
  int iter = 0;
  float absCos = 0.0;
  cerr = 0;

  int numOfIC = numVars;
  float epsilon = 0.0001f;

#ifdef FecgICAmf_LOG_ON
  LOGGER_DEBUG("FastIca, cosh, deflationary");
  LOGGER_DEBUG("epsilon={}", epsilon);
#endif

  MatrixXf W = MatrixXf::Zero(numVars, numVars);
  MatrixXf w(numVars, 1);
  MatrixXf wOld = MatrixXf::Zero(numVars, 1);
  MatrixXf w1(numVars, 1);

  /*
   * 当前 C++ 行为：
   * 只生成一次 w1，后续所有 IC 复用它。
   */
  for (int i = 0; i < numVars; ++i) {
    w1(i, 0) =
        static_cast<float>(rand()) / static_cast<float>(RAND_MAX) - 0.5f;
  }

  if (w_init_out != nullptr) {
    *w_init_out = w1;
  }

  /*
   * Debug buffers.
   *
   * W_init_columns:
   *   每一列记录该 IC 实际使用的初始权重。
   *   当前 C++ 中所有列应该相同，因为每个 IC 都使用同一个 w1。
   *
   * iter_per_ic:
   *   每个 IC 的实际迭代次数。
   *
   * residual_per_ic:
   *   每个 IC 结束时的 residual = 1 - absCos。
   */
  MatrixXf W_init_columns(numVars, numOfIC);
  W_init_columns.setZero();

  VectorXf iter_per_ic(numOfIC);
  iter_per_ic.setZero();

  VectorXf residual_per_ic(numOfIC);
  residual_per_ic.setZero();

  float* tanh_dynamic_array = new float[X.cols()];
  float* tanh2_dynamic_array = new float[X.cols()];

  for (int ic = 0; ic < numOfIC; ++ic) {
    /*
     * 保持当前 C++ 行为：
     * 所有 IC 复用同一个 w1。
     */
    w = w1;

    W_init_columns.col(ic) = w1;

#ifdef FecgICAmf_LOG_ON
    LOGGER_DEBUG("random w is：{}", w);
#endif

    w = w / w.norm();

    for (int j = 0; j < numVars; j++) {
      wOld(j, 0) = 0.0;
    }

    iter = 0;
    absCos = 0.0;

    for (; iter < maxNumIter + 1; ++iter) {
      absCos = 0.0;

      for (int m = 0; m < w.rows(); ++m) {
        absCos += w(m, 0) * wOld(m, 0);
      }

      absCos = std::abs(absCos);

      if (1.0 - absCos < epsilon) {
        break;
      }

      wOld = w;

      /*
       * n 必须每次迭代清零。
       * MATLAB 每轮都是重新计算 sum(1 - Tanh.^2)。
       */
      float n = 0.0;

      for (int m = 0; m < X.cols(); ++m) {
        float Tanh_temp = 0.0;

        for (int k = 0; k < X.rows(); ++k) {
          Tanh_temp += X(k, m) * w(k, 0);
        }

        tanh_dynamic_array[m] = std::tanh(Tanh_temp);

        tanh2_dynamic_array[m] =
            1.0 - std::pow(tanh_dynamic_array[m], 2.0);

        n += tanh2_dynamic_array[m];
      }

      for (int m = 0; m < X.rows(); ++m) {
        float temp = 0.0;

        for (int k = 0; k < X.cols(); ++k) {
          temp += X(m, k) * tanh_dynamic_array[k];
        }

        w(m, 0) =
            temp / static_cast<float>(numSamples)
            - n / static_cast<float>(numSamples) * w(m, 0);
      }

      w = w - W * W.transpose() * w;

      w = w / w.norm();
    }

    W.col(ic) = w;

    const float residual = 1.0 - absCos;

    /*
     * 注意：
     * MATLAB for iter = 1:maxNumIter+1 的 iter 是 1-based。
     * C++ iter 从 0 开始。
     * 为了和 MATLAB 打印/保存可比，这里保存 iter + 1。
     */
    // iter_per_ic(ic) = static_cast<float>(iter + 1);
    const int iter_saved = std::min(iter + 1, maxNumIter + 1);
    iter_per_ic(ic) = static_cast<float>(iter_saved); 
    residual_per_ic(ic) = residual;

    if (residual >= epsilon) {
      cerr = 1;
    }

    if (cerr) {
      LOGGER_DEBUG("Component={}", ic + 1);
      LOGGER_DEBUG("numIt={}, residual={}", iter_saved, residual);
      LOGGER_DEBUG("==> Convergence failure!");
    }
  }

  delete[] tanh_dynamic_array;
  tanh_dynamic_array = nullptr;

  delete[] tanh2_dynamic_array;
  tanh2_dynamic_array = nullptr;

  if (W.cols() == X.rows()) {
    const int call_id = NextIcaCallId();

    const std::string dump_dir =
        MakeContextDir()
        + "/coshFpDeIca_call_"
        + std::to_string(call_id)
        + "_vars_"
        + std::to_string(numVars)
        + "_samples_"
        + std::to_string(numSamples);

    MatrixXf Wt = W.transpose();

    if (W_columns_out != nullptr) {
      *W_columns_out = W;
    }

    if (W_transpose_out != nullptr) {
      *W_transpose_out = Wt;
    }

    SaveMatrixCsvIca(X,
                     dump_dir,
                     "input_X_to_cosh");

    SaveMatrixCsvIca(w1,
                     dump_dir,
                     "w_init_shared");

    SaveMatrixCsvIca(W_init_columns,
                     dump_dir,
                     "W_init_columns");

    SaveMatrixCsvIca(W,
                     dump_dir,
                     "W_final_columns");

    SaveMatrixCsvIca(Wt,
                     dump_dir,
                     "W_transpose_demix");

    /*
     * 兼容旧文件名。
     */
    SaveMatrixCsvIca(Wt,
                     dump_dir,
                     "w1_return_W_transpose");

    ica = Wt * X;

    SaveMatrixCsvIca(ica,
                     dump_dir,
                     "ica_output_Se1");

    SaveVectorCsvIca(iter_per_ic,
                     dump_dir,
                     "iter_per_ic");

    SaveVectorCsvIca(residual_per_ic,
                     dump_dir,
                     "residual_per_ic");

    std::ostringstream meta;
    meta << "method=cosh\n";
    meta << "numVars=" << numVars << "\n";
    meta << "numSamples=" << numSamples << "\n";
    meta << "numOfIC=" << numOfIC << "\n";
    meta << "epsilon=" << std::setprecision(17) << epsilon << "\n";
    meta << "maxNumIter=" << maxNumIter << "\n";
    meta << "cerr=" << cerr << "\n";
    meta << "formula=ica = W_transpose_demix * X\n";
    meta << "C++ init mode=shared w1, all ICs reuse the same w1\n";
    meta << "iter_per_ic is saved as 1-based iteration count, iter + 1\n";

    SaveTextIca(dump_dir,
                "meta",
                meta.str());

    std::cerr << "[ICA_DUMP] context=" << GetIcaDumpContext()
              << ", cosh call_id=" << call_id
              << ", X=" << X.rows() << "x" << X.cols()
              << ", W=" << W.rows() << "x" << W.cols()
              << ", Wt=" << Wt.rows() << "x" << Wt.cols()
              << ", ica=" << ica.rows() << "x" << ica.cols()
              << ", cerr=" << cerr
              << ", dir=" << dump_dir
              << std::endl;
  } else {
    LOGGER_DEBUG("维度错误: W.cols()={}, X.rows()={}", W.cols(), X.rows());
    cerr = 1;
  }
}

// 提供一个简化版本的接口，保持原 C++ 行为，方便调用方使用。
void coshFpDeIca(const MatrixXf X, Ref<MatrixXf> ica, int& cerr)
{
  coshFpDeIca(X,
              ica,
              cerr,
              nullptr,
              nullptr,
              nullptr);
}
// ============================================================
// kurtFpDeIca
// 同步第一轮修正：
//   1. epsilon 用 float；
//   2. dump 分 context 保存。
// 随机策略仍保持原 C++。
// ============================================================

// void kurtFpDeIca(const MatrixXf X, Ref<MatrixXf> ica, int &cerr) {
void kurtFpDeIca(const MatrixXf X,
                 Ref<MatrixXf> ica,
                 int& cerr,
                 MatrixXf* W_columns_out,
                 MatrixXf* W_transpose_out,
                 MatrixXf* w_init_out) {
  srand(1);

  int numVars = X.rows();
  int numSamples = X.cols();

  int maxNumIter = 200;
  int iter = 0;
  float absCos = 0.0;
  cerr = 0;

  int numOfIC = numVars;
  float epsilon = 0.0001f;

#ifdef FecgICAmf_LOG_ON
  LOGGER_DEBUG("FastIca, kurt, deflationary");
  LOGGER_DEBUG("epsilon={}", epsilon);
#endif

  MatrixXf W(numVars, numVars);
  W.setZero(numVars, numVars);

  MatrixXf w(numVars, 1);
  MatrixXf w1(numVars, 1);

  for (int j = 0; j < numVars; j++) {
    w1(j, 0) =
        static_cast<float>(rand()) / static_cast<float>(RAND_MAX) - 0.5f;
  }
  MatrixXf W_init_columns(numVars, numOfIC);
  if (w_init_out != nullptr) {
    *w_init_out = w1;
  }

  SPDLOG_DEBUG("w1:{}", w1);

  MatrixXf ZW3;
  MatrixXf wOld(numVars, 1);
  MatrixXf absCos_Matrix;

  for (int ic = 0; ic < numOfIC; ++ic) {
#ifdef FecgICAmf_LOG_ON
    LOGGER_DEBUG("Component={}", ic);
#endif

    w = w1;
    w = w / w.norm();

    wOld.setZero(numVars, 1);
    iter = 0;

    for (; iter < maxNumIter + 1; ++iter) {
      absCos_Matrix = w.transpose() * wOld;
      absCos = absCos_Matrix(0);
      absCos = std::abs(absCos);

      if (1.0 - absCos < epsilon) {
        break;
      }

      wOld = w;

      ZW3 = X.transpose() * w;
      ZW3 = ZW3.array().cube();

      w = X * ZW3 / static_cast<float>(numSamples) - 3.0 * w;

      w = w - W * W.transpose() * w;
      w = w / w.norm();
    }

#ifdef FecgICAmf_LOG_ON
    LOGGER_DEBUG("numIt={}, residual={}", iter + 1, 1.0 - absCos);
#endif

    W.col(ic) = w;

    if (1.0 - absCos >= epsilon) {
      cerr = 1;
    }

    if (cerr) {
      LOGGER_DEBUG("Component={}", ic + 1);
      LOGGER_DEBUG("numIt={}, residual={}", iter + 1, 1.0 - absCos);
      LOGGER_DEBUG("==> Convergence failure!");
    }
  }

  {
    const int call_id = NextIcaCallId();

    const std::string dump_dir =
        MakeContextDir()
        + "/kurtFpDeIca_call_"
        + std::to_string(call_id)
        + "_vars_"
        + std::to_string(numVars)
        + "_samples_"
        + std::to_string(numSamples);

    MatrixXf Wt = W.transpose();
    if (W_columns_out != nullptr) {
      *W_columns_out = W;
    }

    if (W_transpose_out != nullptr) {
      *W_transpose_out = Wt;
    }

    SaveMatrixCsvIca(X,
                    dump_dir,
                    "input_X_to_kurt");

    SaveMatrixCsvIca(w1,
                    dump_dir,
                    "w_init_shared");

    SaveMatrixCsvIca(W_init_columns,
                    dump_dir,
                    "W_init_columns");

    SaveMatrixCsvIca(W,
                    dump_dir,
                    "W_final_columns");

    SaveMatrixCsvIca(Wt,
                    dump_dir,
                    "w1_return_W_transpose");

    ica = Wt * X;

    SaveMatrixCsvIca(ica,
                    dump_dir,
                    "ica_output_Se1");

    std::cerr << "[ICA_DUMP] context=" << GetIcaDumpContext()
              << ", kurt call_id=" << call_id
              << ", X=" << X.rows() << "x" << X.cols()
              << ", W=" << W.rows() << "x" << W.cols()
              << ", ica=" << ica.rows() << "x" << ica.cols()
              << ", cerr=" << cerr
              << ", dir=" << dump_dir
              << std::endl;
  }
}
void kurtFpDeIca(const MatrixXf X, Ref<MatrixXf> ica, int& cerr)
{
    kurtFpDeIca(X, ica, cerr, nullptr, nullptr, nullptr);
}

// ============================================================
// RunFecgICAmOnce
// 单次运行一个 z-score 模式。
// ============================================================

MatrixXf RunFecgICAmOnce(const MatrixXf& X_input,
                         int fs,
                         int& offline_err,
                         bool use_zscore,
                         const std::string& context)
{
  SetIcaDumpContext(context);

  const int ndt = X_input.rows();
  const int ns = X_input.cols();

  std::printf("[FecgICAm] context=%s | input X shape = %d x %d, fs=%d | zscore=%s\n",
              context.c_str(),
              static_cast<int>(X_input.rows()),
              static_cast<int>(X_input.cols()),
              fs,
              use_zscore ? "ON" : "OFF");

  MatrixXf X_work = X_input;

  const std::string dump_dir = MakeContextDir();

  SaveMatrixCsvIca(X_work,
                   dump_dir,
                   "input_X_original");

  if (use_zscore) {
    VectorXf col_mean = X_work.colwise().mean();
    VectorXf col_std(ns);

    Std_col(X_work, col_std);

    SaveVectorCsvIca(col_mean,
                     dump_dir,
                     "col_mean");

    SaveVectorCsvIca(col_std,
                     dump_dir,
                     "col_std");

    for (int i = 0; i < ns; ++i) {
      X_work.col(i).array() -= col_mean(i);

      if (std::abs(col_std(i)) > static_cast<float>(1e-12)) {
        X_work.col(i) = X_work.col(i) / col_std(i);
      } else {
        LOGGER_DEBUG("FecgICAm warning: col_std({}) is too small: {}", i, col_std(i));
        X_work.col(i).setZero();
      }
    }

    SaveTextIca(dump_dir,
                "preprocess_mode",
                "zscore=ON, old C++ behavior\n");
  } else {
    SaveTextIca(dump_dir,
                "preprocess_mode",
                "zscore=OFF, closer to MATLAB FecgICAm.m wrapper\n");
  }

  SaveMatrixCsvIca(X_work,
                   dump_dir,
                   "X_for_ica");

  MatrixXf X_ica_input = X_work.transpose();

  SaveMatrixCsvIca(X_ica_input,
                   dump_dir,
                   "X_ica_input_transpose");

  MatrixXf Se1(ns, ndt);

  std::printf("[FecgICAm] context=%s | before cosh: X.transpose shape = %d x %d\n",
              context.c_str(),
              static_cast<int>(X_ica_input.rows()),
              static_cast<int>(X_ica_input.cols()));

  int cer = 0;

  coshFpDeIca(X_ica_input, Se1, cer);

  std::printf("[FecgICAm] context=%s | after cosh: Se1 shape = %d x %d | cer=%d\n",
              context.c_str(),
              static_cast<int>(Se1.rows()),
              static_cast<int>(Se1.cols()),
              cer);

  if (cer) {
    kurtFpDeIca(X_ica_input, Se1, cer);

    std::printf("[FecgICAm] context=%s | after kurt: Se1 shape = %d x %d | cer=%d\n",
                context.c_str(),
                static_cast<int>(Se1.rows()),
                static_cast<int>(Se1.cols()),
                cer);
  }

  offline_err = cer;

  MatrixXf Se_output = Se1.transpose();

  SaveMatrixCsvIca(Se1,
                   dump_dir,
                   "Se1_final");

  SaveMatrixCsvIca(Se_output,
                   dump_dir,
                   "Se_output");

  std::printf("[FecgICAm] context=%s | output Se shape = %d x %d\n",
              context.c_str(),
              static_cast<int>(Se_output.rows()),
              static_cast<int>(Se_output.cols()));

  return Se_output;
}

// ============================================================
// FecgICAm
// 默认 z-score OFF，更靠近 MATLAB 原版。
// EHG_ICA_USE_ZSCORE=1 时开启旧 C++ 行为。
// EHG_ICA_DUMP_BOTH_ZSCORE=1 时额外保存另一种模式。
// ============================================================

MatrixXf FecgICAm(MatrixXf &X, int fs, int &offline_err) {
  if (!X.any() || (X.array().isNaN().any())) {
    LOGGER_DEBUG("FecgICAm error :input data is all 0 nan!");
    offline_err = 1;
    return X;
  }

  if (fs != FS) {
    LOGGER_DEBUG("FecgICAm error :input fs is not FS!");
    LOGGER_DEBUG("input fs is:{}", fs);
    LOGGER_DEBUG("FS is:{}", FS);
    offline_err = 1;
    return X;
  }

  const bool active_zscore = IsZscoreEnabled();

  const std::string active_context =
      active_zscore ? "active_zscore_on" : "active_zscore_off";

  int active_err = 0;

  MatrixXf active_result =
      RunFecgICAmOnce(X,
                      fs,
                      active_err,
                      active_zscore,
                      active_context);

  offline_err = active_err;

  /*
   * 调试用：额外跑另一种 z-score 模式并保存。
   * 不影响返回结果。
   */
  if (IsDumpBothZscoreEnabled()) {
    const bool probe_zscore = !active_zscore;

    const std::string probe_context =
        probe_zscore ? "probe_zscore_on" : "probe_zscore_off";

    int probe_err = 0;

    std::printf("[FecgICAm] running probe mode: %s\n",
                probe_context.c_str());

    MatrixXf probe_result =
        RunFecgICAmOnce(X,
                        fs,
                        probe_err,
                        probe_zscore,
                        probe_context);

    (void)probe_result;

    std::printf("[FecgICAm] probe mode finished: %s | err=%d\n",
                probe_context.c_str(),
                probe_err);
  }

  return active_result;
}

// ============================================================
// 原有保存函数：保留
// ============================================================

void saveMatrixToCSV(const std::string &filename, const MatrixXf &matrix) {
    std::ofstream file(filename);

    if (file.is_open()) {
        file << std::setprecision(17);

        for (int i = 0; i < matrix.rows(); ++i) {
            for (int j = 0; j < matrix.cols(); ++j) {
                file << matrix(i, j);

                if (j < matrix.cols() - 1) {
                    file << ",";
                }
            }

            file << "\n";
        }

        file.close();
    } else {
        std::cerr << "Unable to open file: " << filename << std::endl;
    }
}
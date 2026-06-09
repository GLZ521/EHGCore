#include "FecgICAm.h"
#include "constant.h"
#include "core/common/logger.h"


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

namespace {

  static bool IsEnvEnabled(const char* key)
  {
      const char* v = std::getenv(key);
      return v != nullptr && v[0] != '\0' && v[0] != '0';
  }
  
  static bool IsIcaDumpEnabled()
  {
      return IsEnvEnabled("EHG_ICA_DUMP");
  }
  
  static bool IsIcaDumpPrintEnabled()
  {
      return IsEnvEnabled("EHG_ICA_DUMP_PRINT");
  }
  
  static bool IsZscoreEnabled()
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
  
  static bool IsDumpBothZscoreEnabled()
  {
      /*
       * 调试用：
       * 同一次运行额外计算另一种 z-score 模式并保存。
       */
      return IsEnvEnabled("EHG_ICA_DUMP_BOTH_ZSCORE");
  }
  
  static std::string GetIcaDumpRoot()
  {
      const char* p = std::getenv("EHG_ICA_DUMP_ROOT");
  
      if (p != nullptr && p[0] != '\0') {
          return std::string(p);
      }
  
      return "/tmp/ehg_ica_dump";
  }
  
  static int NextIcaCallId()
  {
      static int call_id = 0;
      return call_id++;
  }
  
  /*
   * 以前只有 context，且 MakeContextDir 写死 FecgICAm。
   * 现在拆成 module + context。
   *
   * 例如：
   *   module=FecgICAm, context=active_zscore_off
   *     /tmp/ehg_ica_dump/FecgICAm/active_zscore_off
   *
   *   module=FecgICAf, context=active
   *     /tmp/ehg_ica_dump/FecgICAf/active
   */
  static std::string g_ica_module = "FecgICAm";
  static std::string g_ica_context = "default";
  
  static void SetIcaDumpScope(const std::string& module,
                              const std::string& context)
  {
      g_ica_module = module;
      g_ica_context = context;
  }
  
  static void SetIcaDumpContext(const std::string& context)
  {
      g_ica_context = context;
  }
  
  static std::string GetIcaDumpModule()
  {
      return g_ica_module;
  }
  
  static std::string GetIcaDumpContext()
  {
      return g_ica_context;
  }
  
  static std::string MakeContextDir()
  {
      return GetIcaDumpRoot()
          + "/"
          + GetIcaDumpModule()
          + "/"
          + GetIcaDumpContext();
  }
  
  static void EnsureDirIca(const std::string& dir)
  {
      if (!IsIcaDumpEnabled()) {
          return;
      }
  
      std::error_code ec;
      std::filesystem::create_directories(dir, ec);
  
      if (ec && IsIcaDumpPrintEnabled()) {
          std::cerr << "[ICA_DUMP] failed to create dir: "
                    << dir
                    << ", error=" << ec.message()
                    << std::endl;
      }
  }
  
  static void SaveMatrixCsvIca(const MatrixXf& matrix,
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
          if (IsIcaDumpPrintEnabled()) {
              std::cerr << "[ICA_DUMP] unable to open file: "
                        << file_path
                        << std::endl;
          }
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
  }
  
  static void SaveVectorCsvIca(const VectorXf& vector,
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
          if (IsIcaDumpPrintEnabled()) {
              std::cerr << "[ICA_DUMP] unable to open file: "
                        << file_path
                        << std::endl;
          }
          return;
      }
  
      file << std::setprecision(17);
  
      for (int i = 0; i < vector.size(); ++i) {
          file << vector(i) << "\n";
      }
  }
  
  static void SaveTextIca(const std::string& dir,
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
          if (IsIcaDumpPrintEnabled()) {
              std::cerr << "[ICA_DUMP] unable to open file: "
                        << file_path
                        << std::endl;
          }
          return;
      }
  
      file << text;
  }
  
  /*
   * 记录最近一次 cosh/kurt 调用。
   * RunFecgICAmOnce 最终保存 manifest 时使用它。
   */
  struct IcaCallDebugInfo {
      bool valid = false;
  
      std::string module;
      std::string context;
      std::string method;
  
      int call_id = -1;
      int cerr = -1;
  
      std::string dump_dir;
  
      int x_rows = 0;
      int x_cols = 0;
  
      int w_rows = 0;
      int w_cols = 0;
  
      int ica_rows = 0;
      int ica_cols = 0;
  };
  
  static IcaCallDebugInfo g_last_ica_call;
  
  static void RecordLastIcaCall(const std::string& method,
                                int call_id,
                                int cerr,
                                const std::string& dump_dir,
                                const MatrixXf& X,
                                const MatrixXf& W,
                                const MatrixXf& ica)
  {
      g_last_ica_call.valid = true;
  
      g_last_ica_call.module = GetIcaDumpModule();
      g_last_ica_call.context = GetIcaDumpContext();
      g_last_ica_call.method = method;
  
      g_last_ica_call.call_id = call_id;
      g_last_ica_call.cerr = cerr;
  
      g_last_ica_call.dump_dir = dump_dir;
  
      g_last_ica_call.x_rows = X.rows();
      g_last_ica_call.x_cols = X.cols();
  
      g_last_ica_call.w_rows = W.rows();
      g_last_ica_call.w_cols = W.cols();
  
      g_last_ica_call.ica_rows = ica.rows();
      g_last_ica_call.ica_cols = ica.cols();
  }
  
  static void SaveFinalIcaManifest(const std::string& dir,
                                   const std::string& module,
                                   const std::string& context,
                                   const IcaCallDebugInfo& info,
                                   const MatrixXf& input_X,
                                   const MatrixXf& X_ica_input,
                                   const MatrixXf& Se_final)
  {
      if (!IsIcaDumpEnabled()) {
          return;
      }
  
      EnsureDirIca(dir);
  
      const std::string file_path = dir + "/final_ica_manifest.txt";
      std::ofstream file(file_path);
  
      if (!file.is_open()) {
          if (IsIcaDumpPrintEnabled()) {
              std::cerr << "[ICA_DUMP] unable to open final manifest: "
                        << file_path
                        << std::endl;
          }
          return;
      }
  
      file << "module=" << module << "\n";
      file << "context=" << context << "\n";
  
      if (info.valid) {
          file << "final_method=" << info.method << "\n";
          file << "final_call_id=" << info.call_id << "\n";
          file << "final_cerr=" << info.cerr << "\n";
          file << "final_dir=" << info.dump_dir << "\n";
  
          file << "call_x_rows=" << info.x_rows << "\n";
          file << "call_x_cols=" << info.x_cols << "\n";
          file << "call_w_rows=" << info.w_rows << "\n";
          file << "call_w_cols=" << info.w_cols << "\n";
          file << "call_ica_rows=" << info.ica_rows << "\n";
          file << "call_ica_cols=" << info.ica_cols << "\n";
      } else {
          file << "final_method=unknown\n";
          file << "final_call_id=-1\n";
          file << "final_cerr=-1\n";
          file << "final_dir=\n";
      }
  
      file << "input_rows=" << input_X.rows() << "\n";
      file << "input_cols=" << input_X.cols() << "\n";
  
      file << "xica_rows=" << X_ica_input.rows() << "\n";
      file << "xica_cols=" << X_ica_input.cols() << "\n";
  
      file << "output_rows=" << Se_final.rows() << "\n";
      file << "output_cols=" << Se_final.cols() << "\n";
  
      file << "formula=Se1 = W_transpose_demix * X_ica_input\n";
      file << "Se_output = Se1.transpose()\n";
  }
  
  } // namespace


  void SetFpDeIcaDumpContextForDebug(const std::string& context)
  {
      SetIcaDumpContext(context);
  }
  
  void SetFpDeIcaDumpScopeForDebug(const std::string& module,
                                   const std::string& context)
  {
      SetIcaDumpScope(module, context);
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
    
    RecordLastIcaCall("cosh",
                      call_id,
                      cerr,
                      dump_dir,
                      X,
                      W,
                      ica);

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

      if (IsIcaDumpPrintEnabled()) {
        std::cerr << "[ICA_DUMP] module=" << GetIcaDumpModule()
                  << ", context=" << GetIcaDumpContext()
                  << ", cosh call_id=" << call_id
                  << ", X=" << X.rows() << "x" << X.cols()
                  << ", W=" << W.rows() << "x" << W.cols()
                  << ", Wt=" << Wt.rows() << "x" << Wt.cols()
                  << ", ica=" << ica.rows() << "x" << ica.cols()
                  << ", cerr=" << cerr
                  << ", dir=" << dump_dir
                  << std::endl;
    }
} else {
LOGGER_DEBUG("维度错误: W.cols()={}, X.rows()={}", W.cols(), X.rows());
cerr = 1;
}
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
    MatrixXf* w_init_out)
{
srand(1);

const int numVars = X.rows();
const int numSamples = X.cols();

const int maxNumIter = 200;
const int numOfIC = numVars;
const float epsilon = 0.0001f;

int iter = 0;
float absCos = 0.0f;
cerr = 0;

#ifdef FecgICAmf_LOG_ON
LOGGER_DEBUG("FastIca, kurt, deflationary");
LOGGER_DEBUG("epsilon={}", epsilon);
#endif

/*
* MATLAB:
*   W = zeros(numVars);
*/
MatrixXf W = MatrixXf::Zero(numVars, numVars);

MatrixXf w(numVars, 1);
MatrixXf wOld(numVars, 1);
MatrixXf absCos_Matrix;
MatrixXf ZW3;

/*
* Debug only:
* 每列保存该 IC 对应的初始随机向量。
*
* MATLAB 每个 IC 都会重新执行：
*   w = rand(numVars, 1) - .5;
*
* 所以这里不能所有 IC 共用同一个 w1。
*/
MatrixXf W_init_columns = MatrixXf::Zero(numVars, numOfIC);

/*
* Debug only:
* 记录每个 IC 的迭代次数和最终 residual。
*/
VectorXf iter_per_ic = VectorXf::Zero(numOfIC);
VectorXf residual_per_ic = VectorXf::Zero(numOfIC);

/*
* MATLAB:
*   for ic = 1:numOfIC
*       w = rand(numVars, 1) - .5;
*       w = w / norm(w);
*       wOld = zeros(size(w));
*       ...
*       W(:, ic) = w;
*   end
*/
for (int ic = 0; ic < numOfIC; ++ic) {
#ifdef FecgICAmf_LOG_ON
LOGGER_DEBUG("Component={}", ic + 1);
#endif

/*
* 与 MATLAB 对齐：
* 每个 IC 重新生成一个随机初始向量。
* srand(1) 在函数开头只调用一次，因此随机序列整体可复现。
*/
for (int j = 0; j < numVars; ++j) {
w(j, 0) =
   static_cast<float>(rand()) / static_cast<float>(RAND_MAX) - 0.5f;
}

W_init_columns.col(ic) = w;

const float w_norm0 = w.norm();
if (!std::isfinite(w_norm0) || w_norm0 <= 0.0f) {
cerr = 1;
w.setZero();
W.col(ic).setZero();
iter_per_ic(ic) = 0.0f;
residual_per_ic(ic) = std::numeric_limits<float>::infinity();
continue;
}

w = w / w_norm0;
wOld.setZero(numVars, 1);

iter = 0;
absCos = 0.0f;

for (; iter < maxNumIter + 1; ++iter) {
/*
* MATLAB:
*   absCos = abs(w' * wOld);
*/
absCos_Matrix = w.transpose() * wOld;
absCos = std::abs(absCos_Matrix(0, 0));

/*
* MATLAB:
*   if (1 - absCos < epsilon), break, end
*/
if (1.0f - absCos < epsilon) {
   break;
}

wOld = w;

/*
* MATLAB:
*   w = (Z * ((Z' * w) .^ 3)) / numSamples - 3 * w;
*
* 当前 MATLAB 函数中：
*   Z = X;
*
* 所以 C++ 这里直接使用 X。
*/
ZW3 = X.transpose() * w;
ZW3 = ZW3.array().cube();

w = X * ZW3 / static_cast<float>(numSamples) - 3.0f * w;

/*
* MATLAB:
*   w = w - W * W' * w;
*   w = w / norm(w);
*/
w = w - W * W.transpose() * w;

const float w_norm = w.norm();
if (!std::isfinite(w_norm) || w_norm <= 0.0f) {
   cerr = 1;
   break;
}

w = w / w_norm;
}

const float residual = 1.0f - absCos;

/*
* MATLAB iter 是 1-based。
* C++ iter 从 0 开始，所以保存 iter + 1 更方便和 MATLAB 对齐。
*/
const int iter_saved = std::min(iter + 1, maxNumIter + 1);
iter_per_ic(ic) = static_cast<float>(iter_saved);
residual_per_ic(ic) = residual;

#ifdef FecgICAmf_LOG_ON
LOGGER_DEBUG("numIt={}, residual={}", iter_saved, residual);
#endif

/*
* MATLAB:
*   W(:, ic) = w;
*/
W.col(ic) = w;

/*
* MATLAB:
*   cerr = cerr | (1 - absCos >= epsilon);
*/
if (residual >= epsilon) {
cerr = 1;
}

if (cerr) {
LOGGER_DEBUG("Component={}", ic + 1);
LOGGER_DEBUG("numIt={}, residual={}", iter_saved, residual);
LOGGER_DEBUG("==> Convergence failure!");
}
}

/*
* MATLAB:
*   ica = W' * Z;
*   w1  = W';
*
* 当前 MATLAB 中 Z = X。
*/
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

/*
* 注意：
* w_init_out 这个名字现在有历史包袱。
* 为了对齐 MATLAB 第五输出 w1，这里返回 W'，不是初始随机向量。
*/
if (w_init_out != nullptr) {
*w_init_out = Wt;
}

ica = Wt * X;

SaveMatrixCsvIca(X,
        dump_dir,
        "input_X_to_kurt");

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
* 兼容 MATLAB 第五输出：
*   w1 = W'
*/
SaveMatrixCsvIca(Wt,
        dump_dir,
        "w1_return_W_transpose");

SaveMatrixCsvIca(ica,
          dump_dir,
          "ica_output_Se1");

RecordLastIcaCall("kurt",
           call_id,
           cerr,
           dump_dir,
           X,
           W,
           ica);

SaveVectorCsvIca(iter_per_ic,
        dump_dir,
        "iter_per_ic");

SaveVectorCsvIca(residual_per_ic,
        dump_dir,
        "residual_per_ic");

std::ostringstream meta;
meta << "method=kurt\n";
meta << "numVars=" << numVars << "\n";
meta << "numSamples=" << numSamples << "\n";
meta << "numOfIC=" << numOfIC << "\n";
meta << "epsilon=" << std::setprecision(17) << epsilon << "\n";
meta << "maxNumIter=" << maxNumIter << "\n";
meta << "cerr=" << cerr << "\n";
meta << "formula=ica = W_transpose_demix * X\n";
meta << "MATLAB behavior: each IC uses a fresh rand(numVars,1)-0.5 initialization\n";
meta << "w1_return_W_transpose corresponds to MATLAB output w1 = W'\n";
meta << "W_init_columns is debug only and stores initial random vector per IC\n";
meta << "iter_per_ic is saved as 1-based iteration count, iter + 1\n";

SaveTextIca(dump_dir,
   "meta",
   meta.str());

   if (IsIcaDumpPrintEnabled()) {
    std::cerr << "[ICA_DUMP] module=" << GetIcaDumpModule()
              << ", context=" << GetIcaDumpContext()
              << ", kurt call_id=" << call_id
              << ", X=" << X.rows() << "x" << X.cols()
              << ", W=" << W.rows() << "x" << W.cols()
              << ", Wt=" << Wt.rows() << "x" << Wt.cols()
              << ", ica=" << ica.rows() << "x" << ica.cols()
              << ", cerr=" << cerr
              << ", dir=" << dump_dir
              << std::endl;
}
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
/*
* 关键改动：
* 以前只设置 context，且目录写死 FecgICAm。
* 现在明确设置 module=FecgICAm。
*/
SetIcaDumpScope("FecgICAm", context);

/*
* 清空 last-call 记录。
* 后面 cosh/kurt 会重新写入。
*/
g_last_ica_call = IcaCallDebugInfo{};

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

/*
* 如果 cosh 失败，则调用 kurt。
* 因为 kurtFpDeIca 内部会调用 RecordLastIcaCall，
* 所以后面 final_ica_manifest 会自动指向 kurt 那次。
*/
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

/*
* 关键新增：
* 保存最终采用的 ICA call。
*
* 如果 cosh 成功：
*   final_method=cosh
*   final_dir=.../coshFpDeIca_call_xxx
*
* 如果 cosh 失败且 kurt 成功：
*   final_method=kurt
*   final_dir=.../kurtFpDeIca_call_xxx
*/
SaveFinalIcaManifest(dump_dir,
  "FecgICAm",
  context,
  g_last_ica_call,
  X_input,
  X_ica_input,
  Se_output);

std::printf("[FecgICAm] context=%s | final method=%s | call_id=%d | cerr=%d\n",
context.c_str(),
g_last_ica_call.valid ? g_last_ica_call.method.c_str() : "unknown",
g_last_ica_call.valid ? g_last_ica_call.call_id : -1,
g_last_ica_call.valid ? g_last_ica_call.cerr : -1);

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
#include "FecgICAf.h"
#include "core/common/logger.h"


#include <Eigen/Dense>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <filesystem>
#include <sstream>
#include <string>
#include <vector>

using Eigen::Ref;


// 来自 FecgICAm.cpp，公共头声明
void SetFpDeIcaDumpContextForDebug(const std::string& context);

// cosh/kurt ICA 接口扩展
void coshFpDeIca(const MatrixXf X,
                  Ref<MatrixXf> ica,
                  int& cerr,
                  MatrixXf* W_columns_out,
                  MatrixXf* W_transpose_out,
                  MatrixXf* w_init_out);

void kurtFpDeIca(const MatrixXf X,
                  Ref<MatrixXf> ica,
                  int& cerr,
                  MatrixXf* W_columns_out,
                  MatrixXf* W_transpose_out,
                  MatrixXf* w_init_out);

namespace {
    static bool IsIcaDumpPrintEnabled()
    {
        const char* v = std::getenv("EHG_ICA_DUMP_PRINT");
        return v != nullptr && v[0] != '\0' && std::string(v) != "0";
    }
// ------------------ 环境 & dump ------------------
bool IsEnvEnabled(const char* key)
{
    const char* v = std::getenv(key);
    return v != nullptr && v[0] != '\0' && v[0] != '0';
}

bool IsIcaDumpEnabled() { return IsEnvEnabled("EHG_ICA_DUMP"); }

std::string GetIcaDumpRoot()
{
    const char* p = std::getenv("EHG_ICA_DUMP_ROOT");
    return (p && p[0] != '\0') ? std::string(p) : "/tmp/ehg_ica_dump";
}

void EnsureDirIca(const std::string& dir)
{
    if (!IsIcaDumpEnabled()) return;
    std::error_code ec;
    std::filesystem::create_directories(dir, ec);
    if (ec && IsIcaDumpPrintEnabled()) {
        std::cerr << "[ICA_DUMP] failed to create dir: "
                  << dir << ", error=" << ec.message() << "\n";
    }
}

void SaveMatrixCsvIcaF(const MatrixXf& matrix,
                       const std::string& dir,
                       const std::string& name)
{
    if (!IsIcaDumpEnabled()) return;
    EnsureDirIca(dir);
    std::ofstream file(dir + "/" + name + ".csv");
    if (!file.is_open()) {
        if (IsIcaDumpPrintEnabled()) {
            std::cerr << "[ICA_DUMP] cannot open " << name << "\n";
        }
        return;
    }
    file << std::setprecision(17);
    for (int i = 0; i < matrix.rows(); ++i) {
        for (int j = 0; j < matrix.cols(); ++j) {
            if (j > 0) file << ",";
            file << matrix(i, j);
        }
        file << "\n";
    }
}

void SaveVectorCsvIcaF(const VectorXf& vec,
                       const std::string& dir,
                       const std::string& name)
{
    if (!IsIcaDumpEnabled()) return;
    EnsureDirIca(dir);
    std::ofstream file(dir + "/" + name + ".csv");
    if (!file.is_open()) {
        if (IsIcaDumpPrintEnabled()) {
            std::cerr << "[ICA_DUMP] cannot open " << name << "\n";
        }
        return;
    }
    file << std::setprecision(17);
    for (int i = 0; i < vec.size(); ++i) file << vec(i) << "\n";
}

void SaveTextIcaF(const std::string& dir,
                  const std::string& name,
                  const std::string& text)
{
    if (!IsIcaDumpEnabled()) return;
    EnsureDirIca(dir);
    std::ofstream file(dir + "/" + name + ".txt");
    if (!file.is_open()) {
        if (IsIcaDumpPrintEnabled()) {
            std::cerr << "[ICA_DUMP] cannot open " << name << "\n";
        }
        return;
    }
    file << text;
}

std::string MakeFecgICAfDumpDir() { return GetIcaDumpRoot() + "/FecgICAf/active"; }

// ------------------ 数据标准化 ------------------
MatrixXf NormalizeColumnsLikeMatlabStd(const Ref<const MatrixXf>& Xe,
                                       VectorXf& col_mean,
                                       VectorXf& col_std)
{
    const int ndt = Xe.rows();
    const int ns  = Xe.cols();
    MatrixXf X(ndt, ns);
    col_mean.resize(ns);
    col_std.resize(ns);

    for (int c = 0; c < ns; ++c) {
        float sum = 0.0;
        for (int r = 0; r < ndt; ++r) sum += Xe(r, c);
        float mean = sum / float(ndt);
        col_mean(c) = mean;

        float ss = 0.0;
        for (int r = 0; r < ndt; ++r) { float d = Xe(r,c)-mean; ss += d*d; }
        float sd = (ndt > 1) ? std::sqrt(ss/float(ndt-1)) : 0.0;
        col_std(c) = sd;

        if (!std::isfinite(sd) || std::abs(sd) < 1e-12) {
            X.col(c).setZero();
            LOGGER_DEBUG("[FecgICAf] column {} invalid std={}, set zero", c, sd);
        } else {
            for (int r = 0; r < ndt; ++r) X(r,c) = (Xe(r,c)-mean)/sd;
        }
    }
    return X;
}

void PrintShape(const std::string& name, const MatrixXf& m)
{
    std::printf("[FecgICAf] %s shape = %d x %d\n",
                name.c_str(),
                static_cast<int>(m.rows()),
                static_cast<int>(m.cols()));
}

} // namespace

// ------------------ 主接口 ------------------
MatrixXf FecgICAf(const Ref<const MatrixXf>& Xe,
                  int fs,
                  MatrixXf& Qica,
                  MatrixXf& wf)
{
    const int ndt = Xe.rows();
    const int ns  = Xe.cols();
    const std::string dump_dir = MakeFecgICAfDumpDir();

    std::printf("[FecgICAf] input Xe shape = %d x %d, fs=%d\n", ndt, ns, fs);

    if (ndt < 2 || ns < 1 || fs <= 0) {
        Qica.resize(0,0);
        wf.resize(0,0);
        SaveTextIcaF(dump_dir, "error", "invalid input\n");
        return MatrixXf();
    }

    VectorXf col_mean, col_std;
    MatrixXf X_norm = NormalizeColumnsLikeMatlabStd(Xe, col_mean, col_std);
    MatrixXf X_ica_input = X_norm.transpose().eval();

    SaveMatrixCsvIcaF(Xe, dump_dir, "input_Xe_nxc");
    SaveMatrixCsvIcaF(Xe.transpose().eval(), dump_dir, "input_Xe_raw_transpose");
    SaveVectorCsvIcaF(col_mean, dump_dir, "col_mean");
    SaveVectorCsvIcaF(col_std, dump_dir, "col_std");
    SaveMatrixCsvIcaF(X_norm, dump_dir, "input_Xe_norm_nxc");
    SaveMatrixCsvIcaF(X_ica_input, dump_dir, "input_Xe_norm_ica");

    PrintShape("X_norm", X_norm);
    PrintShape("X_ica_input", X_ica_input);

    MatrixXf Se1(ns, ndt);
    MatrixXf W_columns, W_transpose, w_init;
    int cerr = 0, cerr_cosh = 0, used_method = 1;

    SetFpDeIcaDumpContextForDebug("FecgICAf_active");

    std::printf("[FecgICAf] before cosh: X_ica_input shape = %d x %d\n",
                static_cast<int>(X_ica_input.rows()),
                static_cast<int>(X_ica_input.cols()));
    SetFpDeIcaDumpScopeForDebug("FecgICAf", "active");
    coshFpDeIca(X_ica_input, Se1, cerr, &W_columns, &W_transpose, &w_init);
    cerr_cosh = cerr;

    std::printf("[FecgICAf] after cosh: Se1 shape = %d x %d, cerr=%d\n",
                static_cast<int>(Se1.rows()), static_cast<int>(Se1.cols()), cerr);

    if (cerr) {
        used_method = 2;
        MatrixXf W_columns_kurt, W_transpose_kurt, w_init_kurt;
        cerr = 0;
        Se1.setZero();
        std::printf("[FecgICAf] cosh failed, before kurt\n");
        kurtFpDeIca(X_ica_input, Se1, cerr, &W_columns_kurt, &W_transpose_kurt, &w_init_kurt);
        W_columns = W_columns_kurt;
        W_transpose = W_transpose_kurt;
        w_init = w_init_kurt;
        std::printf("[FecgICAf] after kurt: Se1 shape = %d x %d, cerr=%d\n",
                    static_cast<int>(Se1.rows()), static_cast<int>(Se1.cols()), cerr);
    }

    Qica.resize(0,0);      // MATLAB 第二输出为空
    wf = W_transpose;       // 输出解混矩阵
    MatrixXf Ser_nxs = Se1.transpose().eval();

    SaveMatrixCsvIcaF(Se1, dump_dir, "output_Se1_src_by_time");
    SaveMatrixCsvIcaF(Ser_nxs, dump_dir, "output_Ser_nxs");
    SaveMatrixCsvIcaF(W_columns, dump_dir, "output_W_final_columns");
    SaveMatrixCsvIcaF(W_transpose, dump_dir, "output_W_transpose_demix");
    SaveMatrixCsvIcaF(w_init, dump_dir, "output_w_init");
    SaveMatrixCsvIcaF(wf, dump_dir, "output_wf");
    SaveMatrixCsvIcaF(Qica, dump_dir, "output_Qica_empty");

    std::ostringstream meta;
    meta << "fs=" << fs << "\n";
    meta << "ndt=" << ndt << "\n";
    meta << "ns=" << ns << "\n";
    meta << "cerr_cosh=" << cerr_cosh << "\n";
    meta << "cerr_final=" << cerr << "\n";
    meta << "used_method=" << used_method << "\n";
    SaveTextIcaF(dump_dir, "meta", meta.str());

    std::printf("[FecgICAf] final used_method=%d, cerr_cosh=%d, cerr_final=%d\n",
                used_method, cerr_cosh, cerr);

    PrintShape("Se1", Se1);
    PrintShape("Ser_nxs", Ser_nxs);
    PrintShape("W_columns", W_columns);
    PrintShape("W_transpose", W_transpose);
    PrintShape("wf", wf);
    PrintShape("Qica", Qica);

    return Ser_nxs;
}
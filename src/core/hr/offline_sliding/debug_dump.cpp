#include "debug_dump.h"

#include <cstdlib>
#include <string>
#include <fstream>
#include <iomanip>
#include <sstream>
#include <filesystem>
#include <cstdint>
#include <algorithm>

namespace fs = std::filesystem;

namespace DebugDump {

    bool Enabled()
    {
        const char* v = std::getenv("OFFLINE_DUMP_DISABLE");
    
        if (v != nullptr && v[0] != '\0' && std::string(v) != "0") {
            return false;
        }
    
        return true;
    }
    
    std::string Root()
    {
        const char* p = std::getenv("OFFLINE_DUMP_ROOT");
    
        if (p != nullptr && p[0] != '\0') {
            return std::string(p);
        }
    
        return "./build/offline_sliding_dump/debug";
    }

void EnsureDir(const std::string& dir)
{
    fs::create_directories(dir);
}

void SaveScalarDouble(const std::string& dir,
                      const std::string& name,
                      double value)
{
    if (!Enabled()) {
        return;
    }

    EnsureDir(dir);

    std::ofstream ofs(dir + "/" + name + ".json");
    ofs << std::setprecision(17);
    ofs << "{\n";
    ofs << "  \"name\": \"" << name << "\",\n";
    ofs << "  \"type\": \"double\",\n";
    ofs << "  \"value\": " << value << "\n";
    ofs << "}\n";
}

void SaveScalarInt(const std::string& dir,
                   const std::string& name,
                   int value)
{
    if (!Enabled()) {
        return;
    }

    EnsureDir(dir);

    std::ofstream ofs(dir + "/" + name + ".json");
    ofs << "{\n";
    ofs << "  \"name\": \"" << name << "\",\n";
    ofs << "  \"type\": \"int\",\n";
    ofs << "  \"value\": " << value << "\n";
    ofs << "}\n";
}

void SaveText(const std::string& dir,
              const std::string& name,
              const std::string& text)
{
    if (!Enabled()) {
        return;
    }

    EnsureDir(dir);

    std::ofstream ofs(dir + "/" + name + ".txt");
    ofs << text;
}

void SaveHeadCsv(const Eigen::MatrixXd& m,
                 const std::string& file_path,
                 int max_rows,
                 int max_cols)
{
    std::ofstream ofs(file_path);
    if (!ofs.is_open()) {
        return;
    }

    ofs << std::setprecision(17);

    const int r_lim = std::min<int>(m.rows(), max_rows);
    const int c_lim = std::min<int>(m.cols(), max_cols);

    for (int r = 0; r < r_lim; ++r) {
        for (int c = 0; c < c_lim; ++c) {
            if (c > 0) {
                ofs << ",";
            }
            ofs << m(r, c);
        }
        ofs << "\n";
    }
}

void SaveMatrixDouble(const Eigen::MatrixXd& m,
                      const std::string& dir,
                      const std::string& name)
{
    if (!Enabled()) {
        return;
    }

    EnsureDir(dir);

    const std::string bin_path  = dir + "/" + name + ".bin";
    const std::string dim_path  = dir + "/" + name + ".dim";
    const std::string meta_path = dir + "/" + name + ".json";
    const std::string head_path = dir + "/" + name + "_head.csv";

    {
        std::ofstream dim(dim_path);
        dim << m.rows() << " " << m.cols() << "\n";
    }

    {
        std::ofstream meta(meta_path);
        meta << "{\n";
        meta << "  \"name\": \"" << name << "\",\n";
        meta << "  \"type\": \"double\",\n";
        meta << "  \"rows\": " << m.rows() << ",\n";
        meta << "  \"cols\": " << m.cols() << ",\n";
        meta << "  \"layout\": \"matlab_column_major\"\n";
        meta << "}\n";
    }

    /*
     * 注意：
     * 这里手动按 MATLAB column-major 顺序写。
     * MATLAB fread(fid, [rows, cols], 'double') 可以直接恢复相同形状。
     */
    std::ofstream ofs(bin_path, std::ios::binary);
    for (int c = 0; c < m.cols(); ++c) {
        for (int r = 0; r < m.rows(); ++r) {
            const double v = m(r, c);
            ofs.write(reinterpret_cast<const char*>(&v), sizeof(double));
        }
    }

    SaveHeadCsv(m, head_path, 16, 8);
}

void SaveMatrixfloatAsDouble(const Eigen::MatrixXf& m,
                             const std::string& dir,
                             const std::string& name)
{
    SaveMatrixDouble(m.cast<double>(), dir, name);
}

void SaveVectorInt32(const std::vector<int>& v,
                     const std::string& dir,
                     const std::string& name)
{
    if (!Enabled()) {
        return;
    }

    EnsureDir(dir);

    const std::string bin_path  = dir + "/" + name + "_i32.bin";
    const std::string dim_path  = dir + "/" + name + "_i32.dim";
    const std::string head_path = dir + "/" + name + "_i32_head.csv";

    {
        std::ofstream dim(dim_path);
        dim << v.size() << " " << 1 << "\n";
    }

    {
        std::ofstream ofs(bin_path, std::ios::binary);
        for (int x : v) {
            const std::int32_t y = static_cast<std::int32_t>(x);
            ofs.write(reinterpret_cast<const char*>(&y), sizeof(std::int32_t));
        }
    }

    {
        std::ofstream csv(head_path);
        const size_t n = std::min<size_t>(v.size(), 64);
        for (size_t i = 0; i < n; ++i) {
            csv << v[i] << "\n";
        }
    }
}

void SaveEigenVectorInt32(const Eigen::MatrixXi& v,
                          const std::string& dir,
                          const std::string& name)
{
    if (!Enabled()) {
        return;
    }

    std::vector<int> out;
    out.reserve(static_cast<size_t>(v.size()));

    for (int i = 0; i < v.size(); ++i) {
        out.push_back(v(i));
    }

    SaveVectorInt32(out, dir, name);
}

} // namespace DebugDump
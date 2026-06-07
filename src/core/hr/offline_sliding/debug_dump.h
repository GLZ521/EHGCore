#pragma once

#include <Eigen/Dense>
#include <string>
#include <vector>

namespace DebugDump {

bool Enabled();

std::string Root();

void EnsureDir(const std::string& dir);

void SaveScalarDouble(const std::string& dir,
                      const std::string& name,
                      double value);

void SaveScalarInt(const std::string& dir,
                   const std::string& name,
                   int value);

void SaveText(const std::string& dir,
              const std::string& name,
              const std::string& text);

void SaveMatrixDouble(const Eigen::MatrixXd& m,
                      const std::string& dir,
                      const std::string& name);

void SaveMatrixfloatAsDouble(const Eigen::MatrixXf& m,
                             const std::string& dir,
                             const std::string& name);

void SaveVectorInt32(const std::vector<int>& v,
                     const std::string& dir,
                     const std::string& name);

void SaveEigenVectorInt32(const Eigen::MatrixXi& v,
                          const std::string& dir,
                          const std::string& name);

void SaveHeadCsv(const Eigen::MatrixXd& m,
                 const std::string& file_path,
                 int max_rows = 16,
                 int max_cols = 8);

} // namespace DebugDump
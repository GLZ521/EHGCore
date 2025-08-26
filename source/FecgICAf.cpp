#include "FecgICAf.h"
#include "core/common/logger.h"
#include <vector>
MatrixXf FecgICAf(Ref<MatrixXf> Xe, int fs, Ref<MatrixXf> Qf,
                  Ref<MatrixXf> wf) {

  MatrixXf Se1(Xe.cols(), Xe.rows());

  LOGGER_DEBUG(
      "\n --------------------------------------------------------- \n");
  //    [progpath, progname] = fileparts(which(mfilename));
  //    fLOGGER_DEBUG("Program: %s,  record name: %s\n", progname, cName);

  int ndt = Xe.rows();
  int ns = Xe.cols();

  // float vtime[ndt];
  std::vector<float> vtime(ndt);
  for (int i = 0; i < ndt; i++) {
    vtime[i] = float(i + 1.0) / float(fs);
  }
  VectorXf col_mean = Xe.colwise().mean();
  VectorXf col_std(ns);
  Std_col(Xe, col_std);
  for (int i = 0; i < ns; ++i) {
    Xe.col(i).array() -= col_mean(i);
    Xe.col(i) = Xe.col(i) / col_std(i);
  }

  int cerr = 0;
  coshFpDeIca(Xe.transpose(), Se1, cerr);
  if (cerr)
    kurtFpDeIca(Xe.transpose(), Se1, cerr);

  return Se1.transpose();
}

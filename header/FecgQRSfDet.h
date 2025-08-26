#ifndef ALGORITHM_FECGQRSFDET_H
#define ALGORITHM_FECGQRSFDET_H

#include "Eigen/Core"
#include "Eigen/Dense"
#include "fftw3.h"
#include "fliter.h"
#include "mean.h"
#include "sort.h"
#include <iostream>


using namespace Eigen;
using namespace std;

struct cmpRes {
  int nTP;
  int nFP;
  int nFN;
};

struct QRSFS {
  MatrixXf data;
};

MatrixXf QRSdetectorF1(Ref<MatrixXf> vadx, Ref<MatrixXf> vdx, int fs, float pth,
                       float RRts, float pmQT);
MatrixXf QRSdetectorF2(Ref<MatrixXf> vadx, Ref<MatrixXf> vdx, int fs, float pth,
                       float RRst, float RRsi, float lensi, int fb);
cmpRes QRSdet_ann_cmp(const MatrixXf &qrsD, const MatrixXf &qrsA,
                      float diffMax);
MatrixXi hist(const MatrixXf &x, Ref<MatrixXf> b, int type);
MatrixXf lpc(const MatrixXf &x, int N);
MatrixXf FecgQRSfDet(const MatrixXf &x0, int fs, const MatrixXf &qrsM,
                     int &indexm);

#endif // ALGORITHM_FECGQRSFDET_H

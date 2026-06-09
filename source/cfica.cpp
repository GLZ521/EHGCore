//
// Created by lidon on 2023/12/14.
//
#include "cfica.h"
#include "core/common/logger.h"
#include <vector>

#define fix(x) int((x) > 0 ? floor(x) : ceil(x))

int findTransformLength(const int m) {
  int m1 = 2 * m;
  int a[4] = {2, 3, 5, 7};
  while (true) {
    int r = m1;
    for (int i : a) {
      while ((r > 1) && (r - int(floor(float(r) / float(i))) * i) == 0) {
        r = r / i;
      }
    }
    if (r == 1) {
      break;
    }
    m1 += 1;
  }
  return m1;
}

// xcorr
// x,y is col vector
// x,y is col vector
// if y0=x0 -> autocorr else -> crosscorr
//  xlen must equal to ylen
// option 1==coeff ; 0 nothing
void xcorr(const MatrixXf &x0, const MatrixXf &y0, MatrixXf &out, int option) {
  // x == y

#ifdef XCORR_LOG_ON
  DEBUG("xcorr begin");
#endif
  MatrixXf x1 = x0;
  MatrixXf y1 = y0;
  int len = x0.rows();
  int len1 = y0.rows();
  int m = len;
  if (!(x0.array() - y0.array()).any()) {
    if (len <= 1) {
      if (len == 0) {
        LOGGER_DEBUG("error xcorr x==0");
        return;
      } else {
        x1 = x0.transpose();
        len = x1.rows();
        m = len;
      }
    }
    int mxl = len - 1;
    int m2 = findTransformLength(m);
    MatrixXcd y11(m2, 1);
    MatrixXcd x11 = MatrixXcd ::Zero(m2, 1);
    x11.topRows(x1.rows()) = x1.cast<double>();
    fftw_plan plan = fftw_plan_dft_2d(1, m2, (fftw_complex *)x11.data(),
                                      (fftw_complex *)y11.data(), FFTW_FORWARD,
                                      FFTW_ESTIMATE);
    fftw_execute(plan);
    fftw_destroy_plan(plan);
    MatrixXcd y_temp = MatrixXcd::Zero(m2, 1);
    y_temp.real() = y11.cwiseAbs2();
    y_temp.imag().setZero();
    //        LOGGER_DEBUG("ytemp:: "<<y_temp);
    MatrixXcd R1(m2, 1);
    fftw_plan inv_plan = fftw_plan_dft_2d(1, m2, (fftw_complex *)y_temp.data(),
                                          (fftw_complex *)R1.data(),
                                          FFTW_BACKWARD, FFTW_ESTIMATE);
    fftw_execute(inv_plan);
    fftw_destroy_plan(inv_plan);
    MatrixXf R = R1.real().cast<float>();
    //        LOGGER_DEBUG("R:: "<<R);
    R = R / m2;
    out = MatrixXf ::Zero(2 * mxl + 1, 1);
    out.topRows(mxl) = R.middleRows(m2 - mxl, mxl);
    out.bottomRows(mxl + 1) = R.topRows(mxl + 1);
    if (option == 1) {
      float fa = sqrt(x1.array().abs2().sum() * x1.array().abs2().sum());
      out = out.array() / fa;
    }
  } else { // x!=y
    if (len <= 1 || len1 <= 1) {
      if (len == 0 || len1 == 0 || len != len1) {
        LOGGER_DEBUG("error xcorr x==0 || y==0 || lenx!=leny");
        return;
      } else {
        x1 = x0.transpose();
        y1 = y0.transpose();
        len = x1.rows();
        len1 = y1.rows();
        m = len;
      }
    }
    int mxl = len - 1;
    int m2 = findTransformLength(m);
    MatrixXcd x12(m2, 1);
    MatrixXcd x11 = MatrixXcd ::Zero(m2, 1);
    x11.topRows(x1.rows()) = x1.cast<double>();
    fftw_plan plan = fftw_plan_dft_2d(1, m2, (fftw_complex *)x11.data(),
                                      (fftw_complex *)x12.data(), FFTW_FORWARD,
                                      FFTW_ESTIMATE);
    fftw_execute(plan);
    MatrixXcd y12(m2, 1);
    MatrixXcd y11 = MatrixXcd ::Zero(m2, 1);
    y11.topRows(y1.rows()) = y1.cast<double>();
    fftw_plan plan1 = fftw_plan_dft_2d(1, m2, (fftw_complex *)y11.data(),
                                       (fftw_complex *)y12.data(), FFTW_FORWARD,
                                       FFTW_ESTIMATE);
    fftw_execute(plan1);
    MatrixXcd y_temp(m2, 1);
    y_temp = x12.array() * y12.conjugate().array();
    MatrixXcd R1(m2, 1);
    fftw_plan inv_plan = fftw_plan_dft_2d(1, m2, (fftw_complex *)y_temp.data(),
                                          (fftw_complex *)R1.data(),
                                          FFTW_BACKWARD, FFTW_ESTIMATE);
    fftw_execute(inv_plan);
    MatrixXf R = R1.real().cast<float>();
    R = R / m2;
    fftw_destroy_plan(plan);
    fftw_destroy_plan(plan1);
    fftw_destroy_plan(inv_plan);
    out = MatrixXf ::Zero(2 * mxl + 1, 1);
    out.topRows(mxl) = R.middleRows(m2 - mxl, mxl);
    out.bottomRows(mxl + 1) = R.topRows(mxl + 1);
    if (option == 1) {
      float fa = sqrt(x1.array().abs2().sum() * y1.array().abs2().sum());
      out = out.array() / fa;
    }
  }
#ifdef XCORR_LOG_ON
  DEBUG("xcorr end");
#endif
}

// circshift
// x is a col vector , k is an integer
//%   MOD(x,y) returns x - floor(x./y).*y
//%  REM(x,y)  x - fix(x./y).*y
MatrixXf circShift(const MatrixXf &x, int k) {
  int len = x.rows();
  int numDimsX = 2;
  MatrixXf p(2, 1);
  p << k, 0;
  MatrixXi tmp(len, 1);
  for (int i = 0; i < len; i++) {
    tmp(i, 0) = i;
  }
  tmp = tmp.array() - (k - fix(float(k) / float(len)) * len);
  MatrixXi idx =
      tmp.array() -
      (tmp.array().cast<float>() / float(len)).floor().cast<int>() * len;
  MatrixXf b = x(idx.col(0), 0);
  return b;
}

void circshift(float *a, int p, int len) {
  // float a__1[len / 2];
  std::vector<float> a__1(len / 2);
  int k;
  int ns;
  bool shiftright;
  if (p < 0.0) {
    ns = -p;
    shiftright = false;
  } else {
    ns = p;
    shiftright = true;
  }
  if (ns > len / 2) {
    ns = len - ns;
    shiftright = !shiftright;
  }
  memset(&a__1[0], 0, (unsigned int)(len / 2) * sizeof(float));
  if (shiftright) {
    memcpy(&a__1[0], &a[len - ns], (unsigned int)ns * sizeof(float));
    for (k = len; k >= ns + 1; k--) {
      a[k - 1] = a[(k - ns) - 1];
    }
    memcpy(&a[0], &a__1[0], (unsigned int)ns * sizeof(float));
  } else {
    memcpy(&a__1[0], &a[0], (unsigned int)ns * sizeof(float));
    for (k = 0; k < len - ns; k++) {
      a[k] = a[k + ns];
    }
    memcpy(&a[len - ns], &a__1[0], (unsigned int)ns * sizeof(float));
  }
}

void cfica(const MatrixXf &x, const MatrixXf &refer, int fs, MatrixXf &wout,
           MatrixXf &yout) {

  //    LOGGER_DEBUG("start cfica::");
  double start = clock();
  MatrixXf ref = refer / sqrt(refer.array().square().mean());
  int ICnum = x.rows();
  int IClen = x.cols();
  MatrixXi ref0 = find_loc(ref.transpose());

  MatrixXf w0 = x(all, ref0.col(0)).rowwise().mean();

  w0 = w0 / w0.norm();
  MatrixXf w = w0;
  MatrixXf oldw = w;

    float gamma1 = 10, gamma2 = 10;
    float mu1 = 0, mu2 = 0, OverValue = 1e-4, thr1 = 1;
    int flag = 1, loop = 1, maxIter = 10, decrease = 1;

  MatrixXf y = w.transpose() * x;                    // 1*1000
  MatrixXf r = MatrixXf ::Zero(1, 2 * y.size() - 1); // 1*1999
#ifdef CFICA_LOG_ON
  DEBUG("xcorr begin");
#endif
  xcorr(y.transpose(), y.transpose(), r, 0);
#ifdef CFICA_LOG_ON
  DEBUG("xcorr end");
#endif
  r = r.transpose().eval();

  r(0, int(floor(r.size() / 2.0))) = 0;
  MatrixXf r0 = r.rightCols(r.size() - int(floor(r.size() / 2.0)));
  float thr2 = r0.array().square().mean();
  float scalar = thr2;

    MatrixXf gdg2 = MatrixXf::Zero(x.rows(), 1);

  int len = y.cols();
  std::vector<float> tkt_a(len);
  std::vector<float> tk_a(len);
  std::vector<float> T_a(len);
  // float tkt_a[len],tk_a[len],T_a[len];
  MatrixXf T;
  // 将y转成数组
  while (flag == 1) {
#ifdef CFICA_LOG_ON
    DEBUG("while begin");
    DEBUG("  ICnum  " << ICnum);
    DEBUG("  2*y.size()-1  " << 2 * y.size() - 1);
#endif
    gamma1 = gamma1 * float(1.02);
    gamma2 = gamma2 * float(1.02);

    MatrixXf sumgd2 = MatrixXf ::Zero(ICnum, 1);
    MatrixXf r1 = MatrixXf ::Zero(1, 2 * y.size() - 1);
#ifdef CFICA_LOG_ON
    DEBUG("xcorr begin");
#endif
    xcorr(y.transpose(), y.transpose(), r1, 0);
#ifdef CFICA_LOG_ON
    DEBUG("xcorr end");
#endif
    r1 = r1.transpose().eval();
    r1(0, int(floor(r.size() / 2.0))) = 0.0;
    MatrixXf r11 = r1.rightCols(r.size() - floor(r1.size() / 2.0));
#ifdef CFICA_LOG_ON
    DEBUG("r11 end");
#endif
    if (mu2 == 0) {
      gdg2.array() = 0;
    } else {
      double loop0 = clock();
      float *y_a = y.data(); /// transfer y from matrix to array
      for (int k = 1; k <= IClen - 1; k++) {
        if (k == 1) {
          //                    LOGGER_DEBUG("进入大循环");
        }
        memcpy(&tkt_a[0], &y_a[0], (unsigned int)len * sizeof(float));
        circshift(&tkt_a[0], -k, len);
        memcpy(&tk_a[0], &y_a[0], (unsigned int)len * sizeof(float));
        circshift(&tk_a[0], k, len);
        memset(&tkt_a[len - k], 0, (unsigned int)k * sizeof(float));
        memset(&tk_a[0], 0, (unsigned int)k * sizeof(float));

        for (int i = 0; i < len; i++) {
          T_a[i] = tk_a[i] + tkt_a[i];
        }
        T = Map<MatrixXf>(&T_a[0], len, 1);
        sumgd2 = sumgd2 + x * T * r11(0, k);
        //                MatrixXf tkt = circShift(y.transpose(),-k,tmp);
        //                tkt.bottomRows(k).array()=0;
        //                MatrixXf tk = circShift(y.transpose(),k,tmp);
        //                tk.topRows(k).array()=0;
        //                MatrixXf T=tk.array()+tkt.array();
        //                sumgd2=sumgd2+x*T*r11(0,k);
      }
      double loop1 = clock();
      double loopdu = (double)(loop1 - loop0) / CLOCKS_PER_SEC;
      LOGGER_DEBUG("loop time is {} seconds\n", loopdu);
      gdg2 = float(-2) * sumgd2 / float(IClen);
    }
#ifdef CFICA_LOG_ON
    DEBUG("if end");
#endif
    MatrixXf y1 = y.array().tanh().transpose();

    w = (x * y1) / IClen + mu1 * (x * ref.transpose()) / IClen -
        mu2 * gdg2 / scalar;
    w = w / w.norm();
    y = w.transpose() * x;
    float g1 = thr1 - (y.array() * ref.array()).mean();
    if (g1 > 0)
      thr1 = thr1 * float(0.95);
    float g2 = (thr2 - r11.array().square().mean()) / scalar;
    if (g2 < 0)
      thr2 = thr2 * float(1.03);
    mu1 = max(0, mu1 + gamma1 * g1);
    mu2 = max(0, mu2 + gamma2 * (g2 - float(0.03)));
#ifdef CFICA_LOG_ON
    DEBUG("mu1 end");
#endif
    float wchange = abs(abs((w.transpose() * oldw)(0, 0)) - 1);
    if (wchange < OverValue) {
      //            LOGGER_DEBUG("Converged after " << loop<<" iteration");
      flag = 0;
    }
    if (loop >= maxIter) {
      LOGGER_DEBUG("After {} iteration, still cannot convergent.", loop);
      flag = 0;
    }
    if (decrease == 1 && loop >= 10) {
      maxIter = maxIter * 10;
      decrease = 0;
    }
#ifdef CFICA_LOG_ON
    DEBUG("oldw end");
#endif
    oldw = w;
    loop++;
  }
#ifdef CFICA_LOG_ON
  DEBUG("  w.rows():  " << w.rows() << "  w.cols():  " << w.cols());
  DEBUG("  wout.rows():  " << wout.rows() << "  wout.cols():  " << wout.cols());
  DEBUG("  x.rows():  " << x.rows() << "  x.cols():  " << x.cols());
#endif
  wout = w.transpose();
#ifdef CFICA_LOG_ON
  DEBUG("  wout.rows():  " << wout.rows() << "  wout.cols():  " << wout.cols());
#endif
  yout = wout * x;
#ifdef CFICA_LOG_ON
  DEBUG("  yout.rows():  " << yout.rows() << "  yout.cols():  " << yout.cols());
#endif
  double finish = clock();
  double duration = (double)(finish - start) / CLOCKS_PER_SEC;
  //    LOGGER_DEBUG("cfica time is %f seconds\n", duration);
}

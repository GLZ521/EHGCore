#include "FecgDetrFilt.h"
#include "constant.h"
#include "core/common/logger.h"
#include <vector>

// void butter_low_pass_01(const float* array_in, float* array_out){
//     float temp[col];
//     temp[0] = 0.007792936291952 * array_in[0];
//     for(int i  = 0; i < col - 1; i++) {
//         temp[i + 1] = 0.007792936291952 * array_in[i + 1] + 0.007792936291952
//         * array_in[i] + 0.984414127416097 *  temp[i]; array_out[i] = temp[i];
//     }
//     array_out[col - 1] = temp[col - 1];
// }
//
////数组调转顺序函数
// void reverse(float* array){
//     float temp;
//     for(int i = 0; i < col/2; i++){
//         temp = array[i];
//         array[i] = array[col - 1 - i];
//         array[col - 1 - i] = temp;
//     }
// }

// v是60000*1的矩阵
// void  meanMiMaSc(const MatrixXf v,float nel,int percmi,int percma,float
// &xmeaMi,float &xmeaMa){
//     int v_length = v.rows();
//     if(nel>v_length) nel=v_length;
//     int j = 0;
//     int maxi_length = int(floor(v_length/nel));
//     MatrixXf mini(maxi_length,1);
//     mini.setZero(maxi_length,1);
//
//     MatrixXf maxi = mini;
//     for (int i = 0; i <= v_length-nel; i+=nel) {
//         mini(j,0) = v.col(0)(seq(i,i+nel-1)).minCoeff();
//         maxi(j,0) = v.col(0)(seq(i,i+nel-1)).maxCoeff();
//         j++;
//     }
//     int ii,fi;
//
//     if(percmi<0)ii=1-percmi;
//     else{
//         ii = 1 + int(floor(maxi_length*percmi/100));
//     }
//     if(percma<0)fi=maxi_length+percma;
//     else{
//         fi = maxi_length - int(floor(maxi_length*percma/100));
//     }
//     MatrixXi arr2(maxi_length,1);
//     arr2.setZero(maxi_length,1);
//     quicksort(mini,arr2,0,maxi_length-1,1);
//     quicksort(maxi,arr2,0,maxi_length-1,1);
//     xmeaMi = mini.col(0)(seq(ii-1,fi-1)).mean();
//     xmeaMa = maxi.col(0)(seq(ii-1,fi-1)).mean();
////    SPDLOG_DEBUG( "xmeaMi:" << xmeaMi << endl;
////    SPDLOG_DEBUG( "xmeaMa:" << xmeaMa << endl;
//}

// float median(MatrixXf x){
//     if(x.size()%2==0){
//         return float(x(x.size()/2,0)+x(x.size()/2-1,0))/float (2);
//     } else{
//         return x(x.size()/2,0);
//     }
// }

/**
 *
 * @param x  n*1 的数据，其中0～6 是原始0～m中的中位数，n-6~n
 * 是原始数据中xN-6~len(xN)的中位数
 * @param m  m=2*(0.06*fs) + 1
 * @return
 */
MatrixXf Medfilt1(MatrixXf x, int m) {
  MatrixXf win;
  float *x_a = x.data();

  // float win_a[m];

  std::vector<float> win_a(m);

  int r = x.rows();
  MatrixXf y(r, 1);
  int hw = floor(float(m) / float(2));
  int k = -1;
  MatrixXi index = MatrixXi::Zero(m, 1);
  if (m % 2 == 0) {
    for (int i = 1; i <= r; i++) {
      if (i <= hw) {
        // 双数的时候，会增加奇数个零，一般在前面会比后面对加一个零
        memset(&win_a[0], 0, (unsigned int)(m) * sizeof(float));
        memcpy(&win_a[0], &x_a[0], (unsigned int)(i + hw - 1) * sizeof(float));
        quicksort_num(&win_a[0], 0, m - 1, 1);
        y(i - 1, 0) = win_a[hw];
      } else if (i + hw - 1 < r) {
        if (k == -1) {
          k = 0;
          memset(&win_a[0], 0, (unsigned int)(m) * sizeof(float));
          memcpy(&win_a[0], &x_a[i - hw - 1],
                 (unsigned int)(2 * hw) * sizeof(float));
        } else {
          win_a[k++] = x_a[i + hw - 1];
          if (k > m - 1)
            k = 0;
        }
        // float win1[m];
        std::vector<float> win1(m);
        memcpy(&win1[0], &win_a[0], (unsigned int)(m) * sizeof(float));
        quicksort_num(&win1[0], 0, m - 1, 1);
        y(i - 1, 0) = win1[hw];
      } else {
        memset(&win_a[0], 0, (unsigned int)(m) * sizeof(float));
        memcpy(&win_a[0], &x_a[i - hw - 1],
               (unsigned int)(r - i + hw + 1) * sizeof(float));
        quicksort_num(&win_a[0], 0, m - 1, 1);
        y(i - 1, 0) = win_a[hw];
      }
    }
  } else {
    for (int i = 1; i <= r; i++) {
      if (i <= hw) {
        // 单数的时候，会增加偶数个零，前面和后面加同样多的零
        memset(&win_a[0], 0, (unsigned int)(m) * sizeof(float));
        memcpy(&win_a[0], &x_a[0], (unsigned int)(i + hw) * sizeof(float));
        quicksort_num(&win_a[0], 0, m - 1, 1);
        y(i - 1, 0) = win_a[hw];
      } else if (i + hw < r) {
        if (k == -1) {
          k = 0;
          memset(&win_a[0], 0, (unsigned int)(m) * sizeof(float));
          memcpy(&win_a[0], &x_a[i - hw - 1],
                 (unsigned int)(2 * hw + 1) * sizeof(float));
        } else {
          win_a[k++] = x_a[i + hw - 1];
          if (k > m - 1)
            k = 0;
        }
        // float win1[m];
        std::vector<float> win1(m);
        memcpy(&win1[0], &win_a[0], (unsigned int)(m) * sizeof(float));
        quicksort_num(&win1[0], 0, m - 1, 1);
        y(i - 1, 0) = win1[hw];
      } else {
        memset(&win_a[0], 0, (unsigned int)(m) * sizeof(float));
        memcpy(&win_a[0], &x_a[i - hw - 1],
               (unsigned int)(r - i + hw + 1) * sizeof(float));
        quicksort_num(&win_a[0], 0, m - 1, 1);
        y(i - 1, 0) = win_a[hw];
      }
    }
  }
  return y;
}

/**
 *
 * @param x n*1 的数据，代表每个通道的数据. 1000*16 1012*16
 * @param m 固定值 13
 * @param nit 固定值 1
 * @return
 */
MatrixXf medfilt1mit(MatrixXf x, int m, int nit) {
  int colV;
  if (x.cols() > x.rows()) {
    x = x.transpose().eval(); //.eval是啥
    colV = 0;
  } else {
    colV = 1;
  }
  int n = x.size();
  int m2 = int(floor(float(m) / 2.0));
  float xi = median(x.topRows(min(n, m)));
  float xf = median(x.bottomRows(min(n, m)));
  MatrixXf xt = MatrixXf ::Zero(2 * m2 + n, 1);
  xt.topRows(m2).array() = xi;
  xt.bottomRows(m2).array() = xf;
  xt.middleRows(m2, n) = x;
  for (int i = 0; i < nit; i++) {
    MatrixXf xx = xt;
    xt = Medfilt1(xx, m);
    if ((xt - xx).all() == 0)
      break;
  }
  MatrixXf xmf;
  if (colV == 1) {
    xmf = xt.middleRows(m2, n);
  } else {
    xmf = xt.middleRows(m2, n).transpose();
  }
  //    LOGGER_DEBUG("xmf.size:%d",xmf.size());
  return xmf;
}

/** 函数说明: 低通滤波
 * @param x   60000*4的矩阵，输入已去尖峰噪声后的信号(每列一个通道信号)。
 * @param fs  采样率，采样率为1000。
 * @return Xd  60000*4的矩阵,输出低通滤波后的信号矩阵(每列一个通道信号)。
 */
MatrixXf FecgDetrFilt(const MatrixXf &X, int fs) {
  //    if (X.rows()!=WINDOW_SIZE || X.cols()!= CHANNELS){
  //        LOGGER_DEBUG("FecgDetrFilt error :input data size is wrong!");
  //        LOGGER_DEBUG("input data size is:("<<X.rows()<<","<<X.cols()<<")");
  //        LOGGER_DEBUG("(WINDOW_SIZE,CHANNELS)
  //        is:("<<WINDOW_SIZE<<","<<CHANNELS<<")"); return X;
  //    }
  if (!X.any()) {
    LOGGER_DEBUG("FecgDetrFilt error :input data is all 0!");
    return X;
  }
  if (fs != FS) {
    LOGGER_DEBUG("FecgDetrFilt error :input fs is not FS!");
    LOGGER_DEBUG("input fs is:{}", fs);
    LOGGER_DEBUG("FS is:{}", FS);
    return X;
  }
  //    LOGGER_DEBUG("\n
  //    --------------------------------------------------------- \n");
  //    [progpath, progname] = fileparts(which(mfilename));
  //    fLOGGER_DEBUG('Program: %s,   record name: %s\n', progname, cName);
  int ndt = X.rows();
  int ns = X.cols();

  MatrixXf Xb(ndt, ns);
  // 滤波器代码
  MatrixXf b1(2, 1);
  MatrixXf a1(2, 1);
  // b1<<0.0729596572682667,0.0729596572682667;
  // a1<<1,-0.854080685463467;
    // b1<<0.015466291403103,0.015466291403103;//--250Hz
    // a1<<1,-0.969067417193793;
    b1<< 0.072959657268267,0.072959657268267;//--200Hz
    a1<<1,-0.854080685463467;

  // ns为通道数量
  for (int i = 0; i < ns; ++i) {
    // b1, a1 均为滤波系数
    // X.col(i) 为每一个通道的肌电数据
    Xb.col(i) = filtfilt(b1, a1, X.col(i)); // XXX：低通滤波函数中调用，
  }
  //    SPDLOG_DEBUG( "Xb:" << Xb << endl;
  //    SPDLOG_DEBUG( "Xb的前10行:" << Xb.topRows(10) << endl;
  //    return;
  MatrixXf Xd = X - Xb;
  int RRpmean = 1;
  float ww = floor(RRpmean * 1.5 * fs);
  //    LOGGER_DEBUG("no");
  for (int i = 0; i < ns; i++) {
    MatrixXf x = Xd.col(i);
    float xmeaMi, xmeaMa;

    // XXX::有问题，需要看整体，找整体均值，如果实时形式，会没有效果
    meanMiMaSc(x, ww, 8, 8, xmeaMi, xmeaMa);

    int n = x.rows();
    float thmima = 1.3;
    float xthmi = xmeaMi * thmima;
    float xthma = xmeaMa * thmima;
    MatrixXi iibadDetr;
    iibadDetr.setZero(n, 1);
    int iibadDetr_length = 0;
    for (int j = 0; j < n; ++j) {
      if (x(j, 0) < xthmi || xthma < x(j, 0)) {

        iibadDetr(j, 0) = j;
        iibadDetr_length++;
      }
    }
    //        LOGGER_DEBUG("\nxthmi:%f",xthmi);
    //        LOGGER_DEBUG("\nxthma:%f",xthma);
    //        LOGGER_DEBUG("\niibadDetr_length:%d",iibadDetr_length);
    //        LOGGER_DEBUG("\n1.3*fs:%f\n", 1.3*fs);
    // 需要求出整个iibadDetr，
    if (iibadDetr_length > 1.3 * fs) {
      //            LOGGER_DEBUG("Switching to median filtering,rec=%s, is=%d,
      //            bads=%d\n",cName, i, iibadDetr_length);
      //            LOGGER_DEBUG("第%d个基线未减完！！",i);
      int wm = int(floor(0.26 * fs));
      wm = 2 * int(floor(wm / 2)) + 1;
      Xb.col(i) = medfilt1mit(X.col(i), wm, 1);
      x = X.col(i) - Xb.col(i);
      meanMiMaSc(x, ww, 8, 8, xmeaMi, xmeaMa);
      thmima = 1.3;
      xthmi = xmeaMi * thmima;
      xthma = xmeaMa * thmima;
      for (int j = 0; j < n; ++j) {
        if (x(j, 0) < xthmi) {
          x(j, 0) = xthmi;
        } else if (xthma < x(j, 0)) {
          x(j, 0) = xthma;
        }
      }
      ////这里若为200HZ会报错，因为此时fmaxn>1
      // float fmaxd = 150.0;--为了适配200Hz，改成80
      float fmaxd = 80;
      float fmaxn = fmaxd/(fs/2);
      MatrixXf b2(2,1);
      MatrixXf a2(2,1);
      // b2<<0.337540151883547,0.337540151883547;//--250Hz
      // a2<<1,-0.324919696232906;
      b2<<0.754762724747214,0.754762724747214;//--200Hz
      a2<<1,0.509525449494429;
      //            LOGGER_DEBUG("否有错");
      x = filtfilt(b2, a2, x); // XXX: 在处理每个通道时又被调用了
                               //            LOGGER_DEBUG("是有错");
      Xd.col(i) = x;
    }
  }
  return Xd;
}
#include "FilterUtils.h"
#include "SortUtils.h"

#include <algorithm>
#include <cmath>
#include <cstring>

namespace FilterUtils {

MatrixXf Filter1(const MatrixXf &b,const MatrixXf &a,const MatrixXf &x,const MatrixXf &z){
  if (x.rows() == 0 || x.cols() == 0) {
    return MatrixXf::Zero(x.rows(), std::max<Index>(x.cols(), 1));
  }
  if (b.rows() == 0 || b.cols() == 0 || a.rows() == 0 || a.cols() == 0) {
    return x;
  }
  if (!std::isfinite(a(0, 0)) || std::fabs(a(0, 0)) < 1e-12f) {
    return x;
  }

    int lb=b.rows();
    int la=a.rows();
    MatrixXf y=x;


    y.setZero();
    MatrixXf a1=a;
    MatrixXf b1=b;
    if(a(0,0)!=1){
        a1=a/a(0,0);
        b1=b/a(0,0);
    }
    for(int i=0;i<x.rows();i++){
        for(int k=0;k<lb;k++){
            if(i-k>=0){
                y(i,0)+=b1(k,0)*x(i-k,0);}
        }
        for(int k=1;k<la;k++){
            if(i-k>=0)
                y(i,0)-=a1(k,0)*y(i-k,0);
        }
        if(z.size()!=0){
            if(i<z.rows())
                y(i,0)+=z(i,0);
        }

    }
    return y;
}

///b,a,x均为列向量
/**
 * XXX: 针对单个点，这个函数可能要修改
 * @param b 滤波系数
 * @param a 滤波系数
 * @param x 单一通道中的肌电数据
 * @return
 */
MatrixXf FiltFilt(const MatrixXf &b,const MatrixXf &a,const MatrixXf &x){
  if (x.rows() == 0 || x.cols() == 0) {
    return MatrixXf::Zero(x.rows(), std::max<Index>(x.cols(), 1));
  }
  if (b.rows() == 0 || b.cols() == 0 || a.rows() == 0 || a.cols() == 0) {
    return x;
  }
  if (!std::isfinite(a(0, 0)) || std::fabs(a(0, 0)) < 1e-12f) {
    return x;
  }

    int npts=x.rows();
//    LOGGER_DEBUG(npts);
    int l=b.cols();
//    LOGGER_DEBUG("l===="<<l);
    MatrixXf b1=b/a(0,0);
    MatrixXf a1=a/a(0,0);
    int nb=b.rows();
    int na=a.rows();
    int nfilt=std::max(nb,na);
    int nfact = std::max(1,3*(nfilt-1)); ///length of edge transients
    if (npts <= nfact) {
      // 输入太短时，退化为单次前向滤波，避免边界镜像越界。
      return Filter1(b, a, x, MatrixXf());
    }
    MatrixXf yout=x;
    if(nb<nfilt){
        b1.conservativeResize(nfilt,1);
        b1.bottomRows(nfilt-nb).setZero();
    } else if (na<nfilt){
        a1.conservativeResize(nfilt,1);
        a1.bottomRows(nfilt-na).setZero();
    }
    MatrixXf zi;
    if(nfilt>1){
//        MatrixXf z_t1=MatrixXf ::Identity(nfilt-1,nfilt-1);
///zi = ( eye(nfilt-1) - [-a1(2:nfilt,1), [eye(nfilt-2);zeros(1,nfilt-2)]] ) \
//     z_t3                           z_t2               z_t1
/// ( b1(2:nfilt,1) - b1(1,1)*a1(2:nfilt,1) );
///                   z_t4
        MatrixXf z_t1=MatrixXf::Zero(nfilt-1,nfilt-2);
        z_t1.topRows(nfilt-2)=MatrixXf ::Identity(nfilt-2,nfilt-2);
        MatrixXf z_t2(nfilt-1,nfilt-1);
        z_t2.leftCols(1)=a1(seq(1,nfilt-1,fix<1>),0)*(-1.0);
        z_t2.rightCols(nfilt-2)=z_t1;
        MatrixXf z_t3=MatrixXf ::Identity(nfilt-1,nfilt-1).array()-z_t2.array();

        MatrixXf z_t4(nfilt-1,1);
        z_t4=b1(seq(1,nfilt-1,fix<1>),0)-b1(0,0)*a1(seq(1,nfilt-1,fix<1>),0);
        zi=z_t3.colPivHouseholderQr().solve(z_t4);
    }else{
        //zi(0,1);
        zi.conservativeResize(0,1);
        zi.setZero();////////?
    }

    for(int i=0;i<l;i++){
        MatrixXf ytemp(nfact*2+npts,1);
        ytemp.topRows(nfact)=2*yout(0,0)-yout(seq(nfact,1,fix<-1>),0).array();
        ytemp.bottomRows(nfact)=2*yout(npts-1,0)-yout(seq(npts-2,npts-nfact-1,fix<-1>),0).array();
        ytemp.middleRows(nfact,npts)=yout;
        MatrixXf ytemp1=Filter1(b1.col(i),a1.col(i),ytemp.col(0),zi.col(i)*ytemp(0,0));
        MatrixXf ytemp2=ytemp1(seq(nfact*2+npts-1,0,fix<-1>),0);
        MatrixXf ytemp3=Filter1(b1.col(i),a1.col(i),ytemp2.col(0),zi.col(i)*ytemp2(0,0));
        yout=ytemp3(seq(nfact+npts-1,nfact,fix<-1>),0);
    }
    return yout;
}

/**
 *
 * @param x  n*1 的数据，其中0～6 是原始0～m中的中位数，n-6~n
 * 是原始数据中xN-6~len(xN)的中位数
 * @param m  m=2*(0.06*fs) + 1
 * @return
 */
MatrixXf Medfilt1(MatrixXf x, int m) {
  if (x.rows() == 0 || x.cols() == 0) {
    return MatrixXf::Zero(x.rows(), std::max<Index>(x.cols(), 1));
  }
  if (m <= 1) {
    return x;
  }

  m = std::max(1, m);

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
        int copy_n = std::clamp(i + hw - 1, 0, r);
        memcpy(&win_a[0], &x_a[0], (unsigned int)(copy_n) * sizeof(float));
        SortUtils::QuickSortNum(&win_a[0], 0, m - 1, 1);
        y(i - 1, 0) = win_a[hw];
      } else if (i + hw - 1 < r) {
        if (k == -1) {
          k = 0;
          memset(&win_a[0], 0, (unsigned int)(m) * sizeof(float));
             int copy_n = std::clamp(2 * hw, 0, r - (i - hw - 1));
             memcpy(&win_a[0], &x_a[i - hw - 1],
               (unsigned int)(copy_n) * sizeof(float));
        } else {
          win_a[k++] = x_a[i + hw - 1];
          if (k > m - 1)
            k = 0;
        }
        // float win1[m];
        std::vector<float> win1(m);
        memcpy(&win1[0], &win_a[0], (unsigned int)(m) * sizeof(float));
        SortUtils::QuickSortNum(&win1[0], 0, m - 1, 1);
        y(i - 1, 0) = win1[hw];
      } else {
        memset(&win_a[0], 0, (unsigned int)(m) * sizeof(float));
         int copy_n = std::clamp(r - i + hw + 1, 0, r - (i - hw - 1));
         memcpy(&win_a[0], &x_a[i - hw - 1],
           (unsigned int)(copy_n) * sizeof(float));
        SortUtils::QuickSortNum(&win_a[0], 0, m - 1, 1);
        y(i - 1, 0) = win_a[hw];
      }
    }
  } else {
    for (int i = 1; i <= r; i++) {
      if (i <= hw) {
        // 单数的时候，会增加偶数个零，前面和后面加同样多的零
        memset(&win_a[0], 0, (unsigned int)(m) * sizeof(float));
        int copy_n = std::clamp(i + hw, 0, r);
        memcpy(&win_a[0], &x_a[0], (unsigned int)(copy_n) * sizeof(float));
        SortUtils::QuickSortNum(&win_a[0], 0, m - 1, 1);
        y(i - 1, 0) = win_a[hw];
      } else if (i + hw < r) {
        if (k == -1) {
          k = 0;
          memset(&win_a[0], 0, (unsigned int)(m) * sizeof(float));
             int copy_n = std::clamp(2 * hw + 1, 0, r - (i - hw - 1));
             memcpy(&win_a[0], &x_a[i - hw - 1],
               (unsigned int)(copy_n) * sizeof(float));
        } else {
          win_a[k++] = x_a[i + hw - 1];
          if (k > m - 1)
            k = 0;
        }
        // float win1[m];
        std::vector<float> win1(m);
        memcpy(&win1[0], &win_a[0], (unsigned int)(m) * sizeof(float));
        SortUtils::QuickSortNum(&win1[0], 0, m - 1, 1);
        y(i - 1, 0) = win1[hw];
      } else {
        memset(&win_a[0], 0, (unsigned int)(m) * sizeof(float));
         int copy_n = std::clamp(r - i + hw + 1, 0, r - (i - hw - 1));
         memcpy(&win_a[0], &x_a[i - hw - 1],
           (unsigned int)(copy_n) * sizeof(float));
        SortUtils::QuickSortNum(&win_a[0], 0, m - 1, 1);
        y(i - 1, 0) = win_a[hw];
      }
    }
  }
  return y;
}

namespace FilterConstants {
    static constexpr float Epislon = 1e-10f; // 防止除零的最小阈值
}

void CustomOnlineFilter(const std::vector<float>& bCoeffs, 
                        const std::vector<float>& aCoeffs, 
                        const std::vector<float>& inputSignal, 
                        std::vector<float>& outputSignal, 
                        std::vector<float>& filterState) {
    
    // 1. 防御性检查：检查输入是否为空或分母系数是否合法（防爆炸）
    if (inputSignal.empty() || aCoeffs.empty() || bCoeffs.empty()) {
        return;
    }

    if (std::abs(aCoeffs[0]) < FilterConstants::Epislon) {
        // 分母首项为0会导致计算爆炸，此处强制拦截
        outputSignal.assign(inputSignal.size(), 0.0f);
        return;
    }

    const size_t signalLen = inputSignal.size();
    const float a0 = aCoeffs[0];

    // 2. 计算阶数并对齐系数
    // MATLAB 逻辑: order = max(length(a), length(b)) - 1
    int filterOrder = static_cast<int>(std::max(aCoeffs.size(), bCoeffs.size())) - 1;
    
    std::vector<float> bP = bCoeffs;
    std::vector<float> aP = aCoeffs;
    bP.resize(filterOrder + 1, 0.0f);
    aP.resize(filterOrder + 1, 0.0f);

    // 如果 a[0] != 1, 需归一化系数以保证滤波增益正确且不爆炸
    if (std::abs(a0 - 1.0f) > FilterConstants::Epislon) {
        for (int i = 0; i <= filterOrder; ++i) {
            bP[i] /= a0;
            aP[i] /= a0;
        }
    }

    // 3. 准备输出缓存与状态向量
    outputSignal.assign(signalLen, 0.0f);
    if (filterState.size() != static_cast<size_t>(filterOrder)) {
        filterState.assign(static_cast<size_t>(filterOrder), 0.0f);
    }

    // 4. Direct Form II Transposed 核心迭代
    for (size_t i = 0; i < signalLen; ++i) {
        const float xCurr = inputSignal[i];
        
        // y[i] = b[0] * x[i] + z1[n-1]
        outputSignal[i] = bP[0] * xCurr + (filterOrder > 0 ? filterState[0] : 0.0f);
        const float yCurr = outputSignal[i];

        // 更新中间状态项
        for (int j = 0; j < filterOrder - 1; ++j) {
            // z_j[n] = b[j]*x[n] + z_{j+1}[n-1] - a[j]*y[n]
            filterState[static_cast<size_t>(j)] = bP[static_cast<size_t>(j) + 1] * xCurr 
                                                + filterState[static_cast<size_t>(j) + 1] 
                                                - aP[static_cast<size_t>(j) + 1] * yCurr;
        }
        
        // 更新最后一项状态
        if (filterOrder > 0) {
            filterState[static_cast<size_t>(filterOrder) - 1] = bP[static_cast<size_t>(filterOrder)] * xCurr 
                                                              - aP[static_cast<size_t>(filterOrder)] * yCurr;
        }
    }
}


}
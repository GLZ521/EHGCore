#include "FecgImpArtCanc.h"
#include "core/common/logger.h"
#include "core/hr/offline_sliding/NumericTypes.h"
#include <stdlib.h>
#include "constant.h"
using namespace OfflineSliding;
//MatrixXf Medfilt1(MatrixXf x,int m){
//    MatrixXf win=MatrixXf ::Zero(m,1);
//
//    int r=x.rows();
//    MatrixXf y(r,1);
//    int hw=floor(float(m)/float(2));
//    if(m%2==0) {
//        for (int i = 1; i <= r; i++) {
//            if (i<= hw) {
//                win.topRows(i + hw-1) = x.topRows(i + hw-1);
//                MatrixXi index = MatrixXi::Zero(m, 1);
//                quicksort(win, index, 0, m - 1, 1);
//                y(i-1, 0) = median(win);
//            } else if (i + hw-1 < r) {
//                win= x.middleRows(i - hw - 1, 2 * hw);
//                MatrixXi index = MatrixXi::Zero(m, 1);
//                quicksort(win, index, 0, m - 1, 1);
//                y(i-1, 0) = median(win);
//            } else {
//                win.topRows(r-i+hw+1) = x.bottomRows(r-i+hw+1);
//                MatrixXi index = MatrixXi::Zero(m, 1);
//                quicksort(win, index, 0, m - 1, 1);
//                y(i-1, 0) = median(win);
//            }
//        }
//    }else{
//        for (int i = 1; i <= r; i++) {
//            if (i  <= hw) {
//                win.topRows(i + hw) = x.topRows(i + hw);
//                MatrixXi index = MatrixXi::Zero(m, 1);
//                quicksort(win, index, 0, m - 1, 1);
//                y(i-1, 0) = median(win);
//            } else if (i + hw  < r) {
//                win= x.middleRows(i - hw - 1, 2 * hw+1);
//                MatrixXi index = MatrixXi::Zero(m, 1);
//                quicksort(win, index, 0, m - 1, 1);
//                y(i-1, 0) = median(win);
//            } else {
//                win.topRows(r-i+hw+1) = x.bottomRows(r-i+hw+1);
//                MatrixXi index = MatrixXi::Zero(m, 1);
//                quicksort(win, index, 0, m - 1, 1);
//                y(i-1, 0) = median(win);
//            }
//        }
//    }
//    return y;
//}
//
//
//MatrixXf medfilt1mit(MatrixXf x,int m,int nit){
//    int colV;
//    if(x.cols()>x.rows()){
//        x=x.transpose().eval();
//        colV=0;
//    }else{
//        colV=1;
//    }
//    int n=x.size();
//    int m2=int (floor(float(m)/2.0));
//    float xi=median(x.topRows(min(float(n),float(m))));
//    float xf=median(x.bottomRows(min(float(n),float(m))));
//    MatrixXf xt=MatrixXf ::Zero(2*m2+n,1);
//    xt.topRows(m2).array()=xi;
//    xt.bottomRows(m2).array()=xf;
//    xt.middleRows(m2,n)=x;
//    for(int i=0;i<nit;i++){
//        MatrixXf xx=xt;
//        xt=Medfilt1(xx,m);
//        if((xt-xx).all()==0)
//            break;
//    }
//    MatrixXf xmf;
//    if(colV==1){
//        xmf=xt.middleRows(m2,n-2*m2);
//    }else{
//        xmf=xt.middleRows(m2,n-2*m2).transpose();
//    }
//    return xmf;
//}
MatrixXi find0(MatrixXf a){
    MatrixXi b(a.size(),1);
    int j=0;
    for(int i=0;i<a.size();i++){
        if(a(i,0)>0){
//            b.conservativeResize(j+1,1);
            b(j++,0)=i;
        }
    }
    return b.topRows(j);
}

/**
 *
 * @param x n*1???????????????????????
 * @param the ???? 4
 * @param wm  ???? 12
 * @param pvsc ???? 2
 * @return
 */
MatrixXf ImpArtElimS(MatrixXf x,float the,int wm,int pvsc,int &Elims_w){
#ifdef FECGIMPARTCANC_LOG_ON
    LOGGER_DEBUG("ImpArtElimS begin");
#endif
    int nr=x.rows();
    int nc=x.cols();
    int n;
    if(nc>nr){
        n=nc;
        x=x.transpose().eval();
    }else{
        n=nr;
    }
    MatrixXf xc=x;
    wm=2*int(floor(float(wm)/float(2)))+1;
#ifdef FECGIMPARTCANC_LOG_ON
    LOGGER_DEBUG("medfilt1mit begin");
#endif
    MatrixXf xmed=medfilt1mit(xc,wm,1);
#ifdef FECGIMPARTCANC_LOG_ON
    LOGGER_DEBUG("medfilt1mit is right");
#endif
    //xc : n*1  xmed: n*1 median
    MatrixXf xad=(xc.array()-xmed.array()).abs();
    MatrixXi a1=find0(xad);
    xc = xc - xmed;
    if (a1.isZero()){
        Elims_w = 1;
        LOGGER_DEBUG("ImpArtElimS error : a1 is all 0 in FecgImpArtCanc !");
        return xc;
    }
    // FIXME: ???????????????
    MatrixXf xad0 = xad(a1.col(0),0);
    // FIXME: ??? maxsc??????,?????????
    /*
     * FIXME: maxsc ????????????pvsc????????????????10???????1000
     * XXX??maxsc: ??xad0??????????????xad0.size() - xad0.size()*pvsc/100???????
     * XXX??maxsc: ????xad0?????????????????????????????????????????????????
     * XXX: ???????1???????1000?????????????????????999?????????xad0?????
     * XXX: maxsc???????xad0.size()*pvsc/100 ????????????????????
     * XXX??????????????????1000????????????????????????
     */
    float xadm=maxsc(xad0,pvsc);
    MatrixXf in = xad.array()-the*xadm;
    MatrixXi kv=find0(in);
#ifdef FECGIMPARTCANC_LOG_ON
    LOGGER_DEBUG("if begin");
    LOGGER_DEBUG("kv.size:"<<kv.rows()<<"*"<<kv.cols());
    LOGGER_DEBUG("kv:"<<kv);
#endif
    // XXX: 有什么作用，该怎么处理
    if(kv.size()!=0){
        int i=1;
        while(i<=kv.size()){
            float iivx = kv(i-1,0);
#ifdef FECGIMPARTCANC_LOG_ON
            LOGGER_DEBUG("iivx:"<<iivx);
#endif
            while(i<kv.size() && kv(i,0)==kv(i-1,0)+1)
                i++;
            float ifvx=kv(i-1,0);
#ifdef FECGIMPARTCANC_LOG_ON
            LOGGER_DEBUG("ifvx:"<<ifvx);
#endif
            float xck=(xc(int(max(iivx-1,0)),0)+xc(int(min(ifvx+1,n-1)),0))/float(2);
#ifdef FECGIMPARTCANC_LOG_ON
            LOGGER_DEBUG("xck:"<<xck);
#endif
            xc.middleRows(iivx,ifvx-iivx+1).array()=xck;
            i++;
        }
    }
    /* TODO:在低通滤波和中值滤波中选择其一当做基线，现选择中值滤波结果当做基线处理
     * 低通滤波：信息保留更多，但是基线毛刺噪声大。在计算量上，需重算低通滤波结果，导致计算量更大。
     * 中值滤波：可能会遗漏某个心跳QRS波，但是过滤基线毛刺噪声效果明显。在计算量上，无需重复计算，计算量小。
    */
//    MatrixXf Xb=MatrixXf ::Zero(nr,nc);
//    MatrixXf b11(2,1);
//    MatrixXf a11(2,1);
//    b11<<0.0729596572682667,0.0729596572682667;
//    a11<<1,-0.854080685463467;
//    // ns为通道数量
//    // b1, a1 均为滤波系数// X.col(i) 为每一个通道的肌电数据
//    Xb = filtfilt(b11,a11,xc.col(0));

#ifdef FECGIMPARTCANC_LOG_ON
    LOGGER_DEBUG("ImpArtElimS is right");
#endif
    xmed.resize(0,0);
    xad.resize(0,0);
    xad0.resize(0,0);
    kv.resize(0,0);
    if(nc>nr)
        xc = xc.transpose().eval();
    return xc;
}



/**???????:
* @param x  60000*4????????60s??????????????????????????????????
* @param fs  ??????????????1000??
* @return  60000*4?????,??????????????????????(????????????)??
*/
MatrixXf FecgImpArtCanc(MatrixXf x,int fs,int &offline_on){
//    if (x.cols()!= CHANNELS){
//        LOGGER_DEBUG("FecgImpArtCanc error :input data size is wrong!");
//        LOGGER_DEBUG("input data size is:("<<x.rows()<<","<<x.cols()<<")");
////        LOGGER_DEBUG("(WINDOW_SIZE,CHANNELS) is:("<<WINDOW_SIZE<<","<<CHANNELS<<")");
//        offline_on += 1;
//        return x;
//    }
    if(!x.any()){
        LOGGER_DEBUG("FecgImpArtCanc error :input data is all 0!");
        offline_on += 1;
        return x;
    }
    if(fs!=FS){
        LOGGER_DEBUG("FecgImpArtCanc error :input fs is not FS!");
        LOGGER_DEBUG("input fs is:{}",fs);
        LOGGER_DEBUG("FS is:{}",FS);
        offline_on += 1;
        return x;
    }
    int ndt=x.rows();
    int ns=x.cols();
////Set the first ten samples to the median of the following three
    int npti=10;
    int nptim=3;
    for(int i=0;i<ns;i++){
        x.block(0,i,npti,1).array()=median(x.block(npti,i,nptim,1));
    }
    float the=2;
    int wm=int(floor(0.06*fs));
    int pvsc=2;
    MatrixXf Xc=MatrixXf ::Zero(ndt,ns);
    int Elims_w = 0;
    for(int i=0;i<ns;i++){
#ifdef FECGIMPARTCANC_LOG_ON
        LOGGER_DEBUG("it is "<<i<<" times ImpArtElimS begin:\n");
#endif
        // Jason.Chen ??????????????????????????
        Xc.col(i)=ImpArtElimS(x.col(i),the,wm,pvsc,Elims_w);
    }
    if (Elims_w){
        offline_on += 1;
        return Xc;
    }
    return Xc;
}
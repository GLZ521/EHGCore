#include "constant.h"
#include "FecgQRSmCanc.h"
#include "core/common/logger.h"
#ifdef FecgQRSmCanc_LOG_ON
#include "offline.h"
#endif

using namespace Eigen;
using namespace std;
// MatrixXf weightFun2(int npp,int npd,int fs){
//     int nppc1=floor(float(0.06)*float (fs));
//     int npdc1=floor(float(0.06)*float (fs));
//     int nppc2=floor(float(0.08)*float (fs));
//     int npdc2=int (min(floor(float(0.2)*float (fs)),npd-npdc1));
//     int ii1=1;
//     int ie1=npp-nppc1-nppc2;
//     int ii2=ie1+1;
//     int ie2=ie1+nppc2;
//     int ii3=ie2+1;
//     int ie3=ie2+nppc1+npdc1+1;
//     int ii4=ie3+1;

//     int ie4=ie3+npdc2;
//     int ii5=ie4+1;
//     int ie5=npp+npd+1;
// #ifdef FecgQRSmCanc_LOG_ON
//     LOGGER_DEBUG("ie1:"<<ie1);
//     LOGGER_DEBUG("ie2:"<<ie2);
//     LOGGER_DEBUG("ie3:"<<ie3);
//     LOGGER_DEBUG("ie4:"<<ie4);
//     LOGGER_DEBUG("ie5:"<<ie5);
//     LOGGER_DEBUG("ie1-ii1+1:"<<ie1-ii1+1);
//     LOGGER_DEBUG("ie2-ii2+1:"<<ie2-ii2+1);
//     LOGGER_DEBUG("ie3-ii3+1:"<<ie3-ii3+1);
//     LOGGER_DEBUG("ie4-ii4+1:"<<ie4-ii4+1);
//     LOGGER_DEBUG("ie5-ii5+1:"<<ie5-ii5+1);
// #endif
//     MatrixXf wwg(npp+npd+1,1);
//     wwg.middleRows(ii1-1,ie1-ii1+1).array()=0.2;
//     MatrixXf tmp1(nppc2,1);
//     for(int m=0;m<nppc2;m++){
//         tmp1(m,0)=m+1;
//     }
//     wwg.middleRows(ii2-1,ie2-ii2+1).array()=0.2+0.8*tmp1.array()/nppc2;
//     wwg.middleRows(ii3-1,ie3-ii3+1).array()=1;
//     MatrixXf tmp2(npdc2,1);
//     for(int m=0;m<npdc2;m++){
//         tmp2(m,0)=m+1;
//     }
//     wwg.middleRows(ii4-1,ie4-ii4+1).array()=1-0.8*tmp2.array()/npdc2;
//     wwg.middleRows(ii5-1,ie5-ii5+1).array()=0.2;
//     return wwg;
// }

MatrixXf weightFun2(int npp, int npd, int fs) {
    // 1. 参数有效性检查
    if (npp <= 0 || npd <= 0 || fs <= 0) {
        cerr << "Error: Invalid parameters - npp:" << npp << " npd:" << npd << " fs:" << fs << endl;
        return MatrixXf::Zero(1, 1);
    }

    // 2. 计算分段参数（强制最小值为1）
    int nppc1 = max(1, static_cast<int>(floor(0.06 * fs)));
    int npdc1 = max(1, static_cast<int>(floor(0.06 * fs)));
    int nppc2 = max(1, static_cast<int>(floor(0.08 * fs)));
    int npdc2 = max(1, static_cast<int>(min(floor(0.2 * fs), npd - npdc1)));
    
    // 3. 初始化权重矩阵
    const int total_points = npp + npd + 1;
    MatrixXf wwg(total_points, 1);

    // 4. 安全分段赋值函数
    auto safe_assign = [&wwg](int start, int end, auto value) {
        start = max(0, start);                     // 确保不小于0
        end = min(wwg.rows() - 1, end);            // 确保不超过矩阵范围
        if (start <= end && end < wwg.rows()) {    // 双重检查
            wwg.middleRows(start, end - start + 1).array() = value;
        } else {
            cerr << "Warning: Invalid segment [" << start << "," << end 
                 << "] for matrix size " << wwg.rows() << endl;
        }
    };

    // 5. 分段赋值（修复图片2的错误）
    // 分段1: 前段固定值0.2
    int ie1 = npp - nppc1 - nppc2;
    safe_assign(0, ie1 - 1, 0.2f);

    // 分段2: 线性递增 0.2 -> 1.0
    int ie2 = ie1 + nppc2;
    VectorXf ramp = VectorXf::LinSpaced(nppc2, 0.2f, 1.0f);
    safe_assign(ie1, ie2 - 1, ramp.array());

    // 分段3: 平台段固定值1.0（修复越界点）
    int ii3 = ie2;
    int ie3 = min(total_points - 1, ie2 + nppc1 + npdc1);
    safe_assign(ii3, ie3, 1.0f);

    // 分段4: 线性递减 1.0 -> 0.2
    int ie4 = min(total_points - 1, ie3 + npdc2);
    VectorXf down_ramp = VectorXf::LinSpaced(npdc2, 1.0f, 0.2f);
    safe_assign(ie3 + 1, ie4, down_ramp.array());

    // 分段5: 后段固定值0.2
    safe_assign(ie4 + 1, total_points - 1, 0.2f);

    return wwg;
}



/////////iwq ����

//////diagΪx������ֵ����S�ĶԽ����ϵ�ֵ
//void svd(const MatrixXf x,Ref<MatrixXf> U,Ref<MatrixXf> S,Ref<MatrixXf> V,Ref<MatrixXf> diag){
//    if(x.rows()>x.cols()){
//        JacobiSVD<MatrixXf> svd(x, ComputeThinU | ComputeFullV);
//        diag.resize(x.cols(),1);
//        diag=svd.singularValues();
//        S.resize(x.cols(),x.cols());
//        for(int i=0;i<S.cols();i++){
//            S(i,i)=diag(i,0);
//        }
//        U.resize(x.rows(),x.cols());
//        U=svd.matrixU();
//        V.resize(x.cols(),x.cols());
//        V=svd.matrixV();
//    }else{
//        JacobiSVD<MatrixXf> svd(x, ComputeFullU | ComputeThinV);
//        diag.resize(x.rows(),1);
//        diag=svd.singularValues();
//        S.resize(x.rows(),x.rows());
//        for(int i=0;i<S.rows();i++){
//            S(i,i)=diag(i,0);
//        }
//        U.resize(x.rows(),x.rows());
//        U=svd.matrixU();
//        V.resize(x.rows(),x.cols());
//        V=svd.matrixV();
//    }
//}


/*
 *
 * @param x ��������FecgInterp�ڲ��ķֽ�õ���ԭʼ�ź�Se
 * @param qrsM ��������FecgQRSmDet�õ���ĸ��QRS��λ��
 * @param fs �ڲ���Ƶ��2000���ڲ�ǰΪ1000��
 * @return ���ش�ԭʼ�ź�Se�а���ĸ���ĵ���ź�Xr
 * @author lidongfang
 * @create 2023/11/7
 * */


MatrixXf FecgQRSmCanc(const MatrixXf &x,const MatrixXi &qrsM,int fs,MatrixXf &Se,int &offline_on,MatrixXf &ar){
//    if (x.cols()!= CHANNELS){
//        LOGGER_DEBUG("FecgQRSmCanc error :input data size is wrong!");
//        LOGGER_DEBUG("input data size is:("<<x.rows()<<","<<x.cols()<<")");
////        LOGGER_DEBUG("(WINDOW_SIZE*INTER,CHANNELS) is:("<<WINDOW_SIZE*INTER<<","<<REFER_NUM<<")");
//        offline_on += 1;
//        return x;
//    }
    if(!x.any()){
        LOGGER_DEBUG("FecgQRSmCanc error :input data is all 0!");
        offline_on += 1;
        return x;
    }
    if(!qrsM.any()){
        LOGGER_DEBUG("FecgQRSmCanc error :input qrsM is all 0!");
        offline_on += 1;
        return x;
    }
    if(fs!=FS*INTER){
        LOGGER_DEBUG("FecgQRSmCanc error :input fs*inter is not FS!");
        LOGGER_DEBUG("input fs*inter is:{}",fs);
        LOGGER_DEBUG("FS*inter is:{}",FS*INTER);
        offline_on += 1;
        return x;
    }
    int ndt=x.rows();
    int ns=x.cols();

    int nqrs=qrsM.rows();
//    std::LOGGER_DEBUG("Number of mother detected QRSs="<<nqrs<<);
    MatrixXf rrc=diff(qrsM.cast<float>());/////�ݶ���С
//    LOGGER_DEBUG(rrc);
    MatrixXf rrs=rrc/float(fs);/////�ݶ���С
    float RRmean=meansc(rrs,4,4);

//    float rrstd=Std1(rrs.col(0));
//    std::LOGGER_DEBUG("RR mean = "<<RRmean<<", stdev = "<<rrstd<<);

    int npp=int (floor(float(0.2)*float (fs)));
    int npd=int (floor(float(min(0.5,0.8*(RRmean-0.1)))*float(fs)));
    int npt=1+npp+npd;

////extend the signals in order to manage the first and the last QRS
    MatrixXf Xx=x;
    int npqp=floor(float(0.12)*float (fs));
    int qi;
    int npxp;
    if(qrsM(0,0)-npqp<1){
        qi=2;
        npxp=0;
        Xx.topRows(npqp)=Xx.row(npqp).replicate(npqp,1);
    }else{
        qi=1;
        npxp=int (max(0,float (npp+1-qrsM(0,0))));
        Xx.resize(x.rows()+npxp,x.cols());
        if(npxp>1){
            Xx.topRows(npxp)=x.row(0).replicate(npxp,1);
        }
        Xx.bottomRows(x.rows())=x;
    }
    int npqd=int (floor(float(0.14)*float (fs)));
    int qf=nqrs;
    if(qrsM(last,0)+npqd>x.rows()){
        qf-=1;
        Xx.bottomRows(npqd)=Xx.row(Xx.rows()-npqd-2).replicate(npqd,1);////////////-1?-2
    }
    if (qf<=0) {
        LOGGER_DEBUG("qrsM.shape is : {} * {} )", qrsM.rows(),qrsM.cols());
        LOGGER_DEBUG("qf is : {}",qf);
        LOGGER_DEBUG("qrsM(qf-1,0) is wrong!! ");
        offline_on += 1;
        return x;
    }
    if(rrs.rows()>4){
        if(qrsM(qf-1,0)+0.85*fs*median(rrs.bottomRows(4))<x.rows()){
            int npep=int (floor(max(float(0.1)*float(fs),float(0.15)*float(fs)*rrs.bottomRows(4).mean())));
            Xx.bottomRows(npep)=Xx.row(Xx.rows()-npep-2).replicate(npep,1);
        }
    }else{
        if(qrsM(qf-1,0)+0.85*fs*median(rrs)<x.rows()){
            int npep=int (floor(max(float(0.1)*float(fs),float(0.15)*float(fs)*rrs.mean())));
            Xx.bottomRows(npep)=Xx.row(Xx.rows()-npep-2).replicate(npep,1);
        }
    }
    int npxd=max(0,float(qrsM(qf-1,0)+npd-ndt+1));
    MatrixXf Xx1(Xx.rows()+npxd,Xx.cols());
    Xx1.topRows(Xx.rows())=Xx;
    Xx1.bottomRows(npxd)=x.row(x.rows()-1).replicate(npxd,1);

    int ndtx=Xx1.rows();
    int nqe=qf-qi+1;

////built vectors of indexes (start and end) of QRS window
    MatrixXi iqw=qrsM.middleRows(qi-1,qf-qi+1);
    MatrixXi iw=iqw.array()+npxp-npp;
    MatrixXi fw=iqw.array()+npxp+npd;
    int iwq,fwq;
    MatrixXf A=MatrixXf ::Zero(npt,nqe);
    MatrixXf wwg=weightFun2(npp,npd,fs);
    MatrixXf Xc=MatrixXf ::Zero(ndtx,ns);
    for(int i=0;i<ns;i++){
#ifdef FecgQRSmCanc_LOG_ON
        DEBUG("   big for begin");
#endif
        for(int j=0;j<nqe;j++){
            iwq=iw(j,0);
            fwq=fw(j,0);
            A.col(j)=Xx1.block(iwq,i,fwq-iwq+1,1).array()*wwg.array();/////iwq�Ƿ�Ҫ��һ
        }
        MatrixXf U(1,1);
        MatrixXf S(1,1);
        MatrixXf V(1,1);
        MatrixXf sv(1,1);
        if(A.rows()>A.cols()){
            JacobiSVD<MatrixXf> svd(A, ComputeThinU | ComputeFullV);
            sv.resize(A.cols(),1);
            sv=svd.singularValues();
            S.resize(A.cols(),A.cols());
//            for(int i=0;i<S.cols();i++){
//                S(i,i)=sv(i,0);
//            }
            S=sv.asDiagonal();
            U.resize(A.rows(),A.cols());
            U=svd.matrixU();
            V.resize(A.cols(),A.cols());
            V=svd.matrixV();
        }else{
            JacobiSVD<MatrixXf> svd(A, ComputeFullU | ComputeThinV);
            sv.resize(A.rows(),1);
            sv=svd.singularValues();
            S.resize(A.rows(),A.rows());
//            for(int i=0;i<S.rows();i++){
//                S(i,i)=sv(i,0);
//            }
            S=sv.asDiagonal();
            U.resize(A.rows(),A.rows());
            U=svd.matrixU();
            V.resize(A.rows(),A.cols());
            V=svd.matrixV();
        }
#ifdef FecgQRSmCanc_LOG_ON
//        char * loadpath = "F:\\1.txt";
//        file_output(loadpath,U);
        LOGGER_DEBUG("S:"<<S);
        LOGGER_DEBUG("V:"<<V);
#endif
//        int nds=min(2,S.rows());
        int nds = 1;
//        float pownds=(sv.topRows(nds).array().square().sum())/(sv.topRows(nqe).array().square().sum());
//        LOGGER_DEBUG("is = "<<i<<","<<"pownds = "<<pownds);

        //MatrixXf ar;
        ar=U.leftCols(nds)*S.topLeftCorner(nds,nds)*V.leftCols(nds).transpose();/////

        for(int j=0;j<nqe;j++){
            iwq=iw(j,0);
            fwq=fw(j,0);
            Xc.block(iwq,i,fwq-iwq+1,1)=ar.col(j).array()/wwg.array();///////iwq-1???
        }
#ifdef FecgQRSmCanc_LOG_ON
        DEBUG("for1 end");
#endif
        for(int j=0;j<nqe-1;j++){
            fwq=fw(j,0);
            int iwqs=iw(j+1,0);
            if(iwqs>fwq){
                float dv=Xc(int (iwqs),i)-Xc(int (fwq),i);/////////-1?
                float pv=dv/(iwqs-fwq);
                MatrixXf q(int(iwqs-fwq-1),1);
                for(int m=0;m<q.rows();m++){
                    q(m,0)=m+1;
                }
                Xc.block(fwq+1,i,iwqs-1-fwq,1)=Xc(int (fwq),i)+pv*q.array();
            }
        }
#ifdef FecgQRSmCanc_LOG_ON
        DEBUG("for2 end");
#endif
    }
#ifdef FecgQRSmCanc_LOG_ON
    DEBUG("  big for end");
#endif
    MatrixXf Xc1(Xc.rows()-npxd-npxp,Xc.cols());
    Xc1=Xc.middleRows(npxp,Xc.rows()-npxp-npxd);
    Se=Xc1;
    Xc.resize(0,0);
    MatrixXf Xx2(Xx1.rows()-npxd-npxp,Xx1.cols());
    Xx2=Xx1.middleRows(npxp,Xx1.rows()-npxp-npxd);
    MatrixXf Xe(Xc1.rows()-npxd-npxp,Xc1.cols());
    Xe=Xx2.array()-Xc1.array();
    return Xe;
}

MatrixXf FecgQRSfCanc(const MatrixXf &x,const MatrixXi &qrsM,int fs,MatrixXf &Se,int &offline_on,MatrixXf &ar){
//    if (x.cols()!= CHANNELS){
//        LOGGER_DEBUG("FecgQRSmCanc error :input data size is wrong!");
//        LOGGER_DEBUG("input data size is:("<<x.rows()<<","<<x.cols()<<")");
////        LOGGER_DEBUG("(WINDOW_SIZE*INTER,CHANNELS) is:("<<WINDOW_SIZE*INTER<<","<<REFER_NUM<<")");
//        offline_on += 1;
//        return x ;
//    }
    if(!x.any()){
        LOGGER_DEBUG("FecgQRSmCanc error :input data is all 0!");
        offline_on += 1;
        return x;
    }
    if(!qrsM.any()){
        LOGGER_DEBUG("FecgQRSmCanc error :input qrsM is all 0!");
        offline_on += 1;
        return x;
    }
    if(fs!=FS*INTER){
        LOGGER_DEBUG("FecgQRSmCanc error :input fs*inter is not FS!");
        LOGGER_DEBUG("input fs*inter is:{}",fs);
        LOGGER_DEBUG("FS*inter is:{}",FS*INTER);
        offline_on += 1;
        return x;
    }
    int ndt=int(x.rows());
    int ns=int(x.cols());

    int nqrs=int(qrsM.rows());
//    std::LOGGER_DEBUG("Number of fetal detected QRSs="<<nqrs<<);
    MatrixXf rrc=diff(qrsM.cast<float>());/////�ݶ���С
//    LOGGER_DEBUG(rrc);
    MatrixXf rrs=rrc/float(fs);/////�ݶ���С
    float RRmean=meansc(rrs,4,4);

//    float rrstd=Std1(rrs.col(0));
//    std::LOGGER_DEBUG("RR mean = "<<RRmean<<", stdev = "<<rrstd<<);

    int npp=int (floor(float(0.15)*float (fs)));
    int npd=int (floor(float(min(0.35,0.8*(RRmean-0.1)))*float(fs)));
    int npt=1+npp+npd;

////extend the signals in order to manage the first and the last QRS
    MatrixXf Xx=x;
    int npqp=floor(float(0.12)*float (fs));
    int qi;
    int npxp;
    if(qrsM(0,0)-npqp<1){
        qi=2;
        npxp=0;
        Xx.topRows(npqp)=Xx.row(npqp).replicate(npqp,1);
    }else{
        qi=1;
        npxp=int (max(0,float (npp+1-qrsM(0,0))));
        Xx.resize(x.rows()+npxp,x.cols());
        if(npxp>1){
            Xx.topRows(npxp)=x.row(0).replicate(npxp,1);
        }
        Xx.bottomRows(x.rows())=x;
    }
    int npqd=int (floor(float(0.14)*float (fs)));
    int qf=nqrs;
    if(qrsM(last,0)+npqd>x.rows()){
        qf-=1;
        Xx.bottomRows(npqd)=Xx.row(Xx.rows()-npqd-2).replicate(npqd,1);////////////-1?-2
    }
    if(rrs.rows()>4){
        if(qrsM(qf-1,0)+0.85*fs*median(rrs.bottomRows(4))<x.rows()){
            int npep=int (floor(max(float(0.1)*float(fs),float(0.15)*float(fs)*rrs.bottomRows(4).mean())));
            Xx.bottomRows(npep)=Xx.row(Xx.rows()-npep-2).replicate(npep,1);
        }
    }else{
        if(qrsM(qf-1,0)+0.85*fs*median(rrs)<x.rows()){
            int npep=int (floor(max(float(0.1)*float(fs),float(0.15)*float(fs)*rrs.mean())));
            Xx.bottomRows(npep)=Xx.row(Xx.rows()-npep-2).replicate(npep,1);
        }
    }
    int npxd=max(0,float(qrsM(qf-1,0)+npd-ndt+1));
    MatrixXf Xx1(Xx.rows()+npxd,Xx.cols());
    Xx1.topRows(Xx.rows())=Xx;
    Xx1.bottomRows(npxd)=x.row(x.rows()-1).replicate(npxd,1);

    int ndtx=Xx1.rows();
    int nqe=qf-qi+1;

////built vectors of indexes (start and end) of QRS window
    MatrixXi iqw=qrsM.middleRows(qi-1,qf-qi+1);
#ifdef FecgQRSmCanc_LOG_ON
    LOGGER_DEBUG("iqw.size():"<<iqw.rows()<<" * "<<iqw.cols());
    LOGGER_DEBUG("npp:"<<npp);
    LOGGER_DEBUG("npd:"<<npd);
#endif
    MatrixXi iw=iqw.array()+npxp-npp;
    MatrixXi fw=iqw.array()+npxp+npd;
    int iwq,fwq;
//    DEBUG(" iw is ::  "<<iw);
//    DEBUG(" fw is ::  "<<fw);
    MatrixXf A=MatrixXf ::Zero(npt,nqe);
    MatrixXf wwg=weightFun2(npp,npd,fs);
#ifdef FecgQRSmCanc_LOG_ON
    LOGGER_DEBUG("wwg:"<<wwg);
#endif
    MatrixXf Xc=MatrixXf ::Zero(ndtx,ns);
#ifdef FecgQRSmCanc_LOG_ON
    LOGGER_DEBUG("bofore for is right:");
    DEBUG(" i ns is ::  "<<ns);
    DEBUG(" j nqe is ::  "<<nqe);
    DEBUG(" iw is ::  "<<iw);
    DEBUG(" fw is ::  "<<fw);
#endif
    int row_begin,row_end;
    for(int i=0;i<ns;i++){
#ifdef FecgQRSmCanc_LOG_ON
        DEBUG("  i is ::  "<<i);
#endif
        for(int j=0;j<nqe;j++){
            iwq=iw(j,0);
            fwq=fw(j,0);
#ifdef FecgQRSmCanc_LOG_ON
            DEBUG("  j is ::  "<<j);
            DEBUG("  iwq is ::  "<<iwq);
            DEBUG("  fwq is ::  "<<fwq);
#endif
            row_begin = max(0,iwq);
            row_end = max(0,fwq-iwq+1);
            if (row_end<0){
                LOGGER_DEBUG("FecgQRSfCanc error : row_end < 0 !:: {}  <  0  ",row_begin);
                LOGGER_DEBUG("FecgQRSfCanc error : index is wrong!");
                offline_on += 1;
                return x;
            }
            A.col(j)=Xx1.block(row_begin,i,row_end,1).array()*wwg.array();/////iwq�Ƿ�Ҫ��һ
        }
        MatrixXf U(1,1);
        MatrixXf S(1,1);
        MatrixXf V(1,1);
        MatrixXf sv(1,1);
        if(A.rows()>A.cols()){
            JacobiSVD<MatrixXf> svd(A, ComputeThinU | ComputeFullV);
            sv.resize(A.cols(),1);
            sv=svd.singularValues();
            S.resize(A.cols(),A.cols());
//            for(int i=0;i<S.cols();i++){
//                S(i,i)=sv(i,0);
//            }
            S=sv.asDiagonal();
            U.resize(A.rows(),A.cols());
            U=svd.matrixU();
            V.resize(A.cols(),A.cols());
            V=svd.matrixV();
        }else{
            JacobiSVD<MatrixXf> svd(A, ComputeFullU | ComputeThinV);
            sv.resize(A.rows(),1);
            sv=svd.singularValues();
            S.resize(A.rows(),A.rows());
//            for(int i=0;i<S.rows();i++){
//                S(i,i)=sv(i,0);
//            }
            S=sv.asDiagonal();
            U.resize(A.rows(),A.rows());
            U=svd.matrixU();
            V.resize(A.rows(),A.cols());
            V=svd.matrixV();
        }
#ifdef FecgQRSmCanc_LOG_ON
//        char * loadpath = "F:\\1.txt";
//        file_output(loadpath,U);
        LOGGER_DEBUG("S:"<<S);
        LOGGER_DEBUG("V:"<<V);
#endif
        int nds=min(4,S.rows());
//        float pownds=(sv.topRows(nds).array().square().sum())/(sv.topRows(nqe).array().square().sum());
//        LOGGER_DEBUG("is = "<<i<<","<<"pownds = "<<pownds);

        //MatrixXf ar;
#ifdef FecgQRSmCanc_LOG_ON
        LOGGER_DEBUG("ar is right?");
#endif
        ar=U.leftCols(nds)*S.topLeftCorner(nds,nds)*V.leftCols(nds).transpose();/////
#ifdef FecgQRSmCanc_LOG_ON
        LOGGER_DEBUG("ar is right!");
#endif
        for(int j=0;j<nqe;j++){
            iwq=iw(j,0);
            fwq=fw(j,0);
#ifdef FecgQRSmCanc_LOG_ON
            DEBUG("  j is ::  "<<j);
            DEBUG("  iwq is ::  "<<iwq);
            DEBUG("  fwq is ::  "<<fwq);
#endif
            row_begin = max(0,iwq);
            row_end = max(0,fwq-iwq+1);
            if (row_end<0){
                LOGGER_DEBUG("FecgQRSfCanc error : row_end < 0 !::  {}  <  0  ",row_begin);

                LOGGER_DEBUG("FecgQRSfCanc error : index is wrong!");
                offline_on += 1;
                return x;
            }
            Xc.block(row_begin,i,row_end,1)=ar.col(j).array()/wwg.array();///////iwq-1???
#ifdef FecgQRSmCanc_LOG_ON
            LOGGER_DEBUG("Xc.block is right");
#endif
        }

        for(int j=0;j<nqe-1;j++){
            fwq=fw(j,0);
            int iwqs=iw(j+1,0);
            if(iwqs>fwq){
                float dv=Xc(int (iwqs),i)-Xc(int (fwq),i);/////////-1?
                float pv=dv/(iwqs-fwq);
                MatrixXf q(int(iwqs-fwq-1),1);
                for(int m=0;m<q.rows();m++){
                    q(m,0)=m+1;
                }
                Xc.block(fwq+1,i,iwqs-1-fwq,1)=Xc(int (fwq),i)+pv*q.array();
            }
        }
    }
#ifdef FecgQRSmCanc_LOG_ON
    LOGGER_DEBUG("after for is right:");
#endif
    MatrixXf Xc1(Xc.rows()-npxd-npxp,Xc.cols());
    Xc1=Xc.middleRows(npxp,Xc.rows()-npxp-npxd);
    Se=Xc1;
    Xc.resize(0,0);
    MatrixXf Xx2(Xx1.rows()-npxd-npxp,Xx1.cols());
    Xx2=Xx1.middleRows(npxp,Xx1.rows()-npxp-npxd);
    MatrixXf Xe(Xc1.rows()-npxd-npxp,Xc1.cols());
    Xe=Xx2.array()-Xc1.array();
    return Xe;
}


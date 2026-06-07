#include "FecgQRSmDet.h"
#include "core/common/logger.h"
#include "core/hr/offline_sliding/NumericTypes.h"
#include "constant.h"
/**
 * @param vadx ???????????????
 * @param vdx ?????????
 * @param fs ???????????2000???????1000??
 * @param pth ?????????
 * @param RRts ????????RR??????
 * @param pmQT
 * @return ?????????????QRs  ??
 * @author lidongfang
 * @update 2023/11/1
 * */

// 修改心率上限为300 bpm
const float MIN_HR = 20.0f;   // 最低心率 (bpm)
const float MAX_HR = 300.0f;  // 最高心率 (bpm) - 从250改为300
const float DEFAULT_HR = 80.0f; // 默认心率 (bpm)

MatrixXi QRSdetectorM( Ref<MatrixXf> vadx,Ref< MatrixXf> vdx,int fs, float pth, float RRts,int pmQT ){
    // 心率自适应参数
    float hr = 60.0f / RRts; // 当前心率 (bpm)
    // 修改心率比率上限为3.75 (300/80=3.75)
    float hr_ratio = hr / DEFAULT_HR;
    hr_ratio = (hr_ratio < 0.4f) ? 0.4f : (hr_ratio > 3.75f) ? 3.75f : hr_ratio;
    
    // 动态调整参数以适应宽心率范围
    float sqRRts = sqrtf(RRts);
    
    // 支持高心率：缩短QT间期上限
    float QTlen = 0.42f * sqRRts;
    QTlen = (QTlen < 0.20f) ? 0.20f : (QTlen > 0.50f) ? 0.50f : QTlen; // 上限从0.60改为0.50
    
    // 动态QRS宽度计算 - 支持更窄的QRS波
    float qrs_width = 0.05f + 0.25f * sqRRts;
    qrs_width = (qrs_width < 0.02f) ? 0.02f : (qrs_width > 0.18f) ? 0.18f : qrs_width; // 下限从0.03改为0.02
    int QRSd = round(qrs_width * fs);
    
    // 动态不应期设置 - 缩短上限
    float refractory = 0.07f + pmQT * QTlen;
    refractory = (refractory < 0.10f) ? 0.10f : (refractory > 0.40f) ? 0.40f : refractory; // 上限从0.45改为0.40
    int maskQT = round(refractory * fs);
    
    // 噪声抑制窗口 - 降低下限
    float nsd_factor = 0.078f * sqRRts;
    nsd_factor = (nsd_factor < 0.03f) ? 0.03f : (nsd_factor > 0.15f) ? 0.15f : nsd_factor; // 下限从0.04改为0.03
    int nsd = round(nsd_factor * fs);
    
    // 自适应阈值参数 - 根据心率调整
    float rthT = 2.4f * hr_ratio;
    rthT = (rthT < 1.2f) ? 1.2f : (rthT > 4.5f) ? 4.5f : rthT; // 下限从1.5改为1.2，上限从3.0改为4.5
    
    float RRtc=float (fs)*RRts;
    int nqappr=int(floor(float(1.2)*float (vadx.size())/RRtc));
    MatrixXi QRSref=MatrixXi ::Zero(nqappr,1);
    MatrixXi inizio=MatrixXi ::Zero(nqappr,1);
    MatrixXi vimaxd=MatrixXi ::Zero(nqappr,1);
    MatrixXi fine=MatrixXi ::Zero(nqappr,1);

    int isai=int (float (1.5)*float (fs));
    int fsai=int (min(vadx.size(),floor(float(60) *RRtc)));
    int w2=int(floor(float(2)*RRtc));
    float mD2=meanMaxSc(vadx.middleRows(isai-1,fsai-isai+1), w2, 1,1);
    float meaD=mD2;
    float th=pth*meaD;
    float minD;
    float maxD;
    mimaxsc(vdx.middleRows(isai-1,fsai-isai+1),1,1,minD,maxD);
    MatrixXf vsdx;
    if(maxD>-minD* float(1.1))
        vsdx=vdx;
    else
        vsdx=-vdx;

    int jq=1;
    int QRS=0;
    float maxd=0;
    int imaxd=1;
    float RRcm=RRtc;
    int iinizio=-maskQT;
    int ifine=iinizio;

    for(int i=1;i<=vadx.size();i++){
        float vadxi=vadx(i-1,0);
        if(QRS){
            if(vadxi<th){
                if(jq>=nqappr){
                    inizio.conservativeResize(jq,1);
                    vimaxd.conservativeResize(jq,1);
                    QRSref.conservativeResize(jq,1);
                    fine.conservativeResize(jq,1);
                }
                inizio(jq-1,0)=iinizio;
                vimaxd(jq-1,0)=imaxd;
                ifine=i;
                fine(jq-1,0)=i;
                float maxdc=min(maxd,th* float(4));
//                float maxs;
                int imaxs,imaxs1;
                vsdx.middleRows(int(max(float (iinizio),1.0))-1,int(min(float(ifine),float(vsdx.size())))-int(max(float (iinizio),1.0))+1).maxCoeff(&imaxs,&imaxs1);
                QRSref(jq-1,0)=int(max(float(iinizio),1.0))-1+imaxs;
                meaD=float (0.97)*meaD+float (1-0.97)*maxdc;
                th=pth*meaD;
                if(jq>1){
                    int RRcj=QRSref(jq-1,0)-QRSref(jq-2,0);
                    RRcm=RRcm+float (0.97)*sign(float(RRcj)-RRcm)*min(abs(float(RRcj)-RRcm),float(0.1)*RRcm);
                    float RRsm=RRcm/float (fs);
                    // 修改心率边界保护：20-300bpm对应0.2-3.0秒
                    if(RRsm < 0.2f || RRsm > 3.0f) { // 原为 RRsm<RRts*0.4 || RRsm>RRts*2.5
                        RRsm=RRts;
                        RRcm=RRsm*float (fs);
                    }
                    float sqRRsm=sqrtf(RRsm);
                    QTlen=float (0.42)*sqRRsm;
                    maskQT=int(round((float(0.07)+float(pmQT)*QTlen)* float(fs)));
//                    nsp=roundf(float(0.15)*sqRRsm* float(fs));
                    nsd=int (round(float(0.078)*sqRRsm*float(fs)));
                }
                QRS=0;
                jq+=1;
            } else if (vadxi>maxd){
                imaxd=i;
                maxd=vadxi;
            }

        } else if (vadxi>th){
            if(i<iinizio+QRSd || i<ifine+nsd){
                if(jq>1)
                    jq-=1;
                ifine=i;
                if(vadxi>maxd){
                    imaxd=i;
                    maxd=vadxi;
                }
                QRS=1;
            } else if (vadxi>th*(rthT-(rthT-1.0)* float(i-ifine)/ float(maskQT))){
                imaxd=i;
                iinizio=i;
                maxd=vadxi;
                QRS=1;
            }
        }
    }
    if(jq>1)
        QRSref.conservativeResize(jq-1,1);
    else
        QRSref.resize(0,0);
    return QRSref;
}

/////////???row==ns col==ndt
/**
 *
 * @param se ????ica????????????
 * @param fs ????????2000???????1000??
 * @return ??????????????????QRS????  ??
 * @author LiDongFang
 * @update 2023/11/7
*/
MatrixXi FecgQRSmDet(const MatrixXf &se , int fs ,int &indexm){
    // 缩短窗口大小限制
    int w8 = 8 * fs;  // 8秒窗口
    w8 = (w8 < 1 * fs) ? 1 * fs : (w8 > 15 * fs) ? 15 * fs : w8; // 上限从20秒改为15秒
    
    int w2 = 2 * fs;   // 2秒窗口  
    w2 = (w2 < round(0.3f * fs)) ? round(0.3f * fs) : (w2 > 5 * fs) ? 5 * fs : w2; // 下限从0.5改为0.3，上限从6改为5
    
    int w02 = round(0.15f * fs); // 0.15秒窗口
    
//    int learning;
//    if(!if_learn)
//        learning=0;
//    else
//        learning=1;
//    if (se.cols() != REFER_NUM){
//        cout<<"FecgQRSmDet error :input data size is wrong!"<<endl;
//        cout<<"input data size is:("<<se.rows()<<","<<se.cols()<<")"<<endl;
////        cout<<"(WINDOW_SIZE*inter,CHANNELS) is:("<<WINDOW_SIZE*INTER<<","<<REFER_NUM<<")"<<endl;
//    }
    if(!se.any()){
        cout<<"FecgQRSmDet error :input data is all 0!"<<endl;
    }
    if(fs!=FS*INTER){
        cout<<"FecgQRSmDet error :input fs*inter is not FS!"<<endl;
        cout<<"input fs*inter is:"<<fs<<endl;
        cout<<"FS*inter is:"<<FS*INTER<<endl;
    }
#ifdef FECGQRSMDet_LOG_ON
    DEBUG("FecgQRSmDet begin");
#endif
////-----------    ?????
    int ndt=se.rows();
    int ns=se.cols();
    MatrixXf x(ndt,ns);
    for(int i=0;i<ns;i++){
        x.col(i)=(se.col(i).array()-se.col(i).mean())/Std1(se.col(i));
    }
#ifdef FECGQRSMDet_LOG_ON
    DEBUG("for right");
#endif
    MatrixXf ecg=x;
    MatrixXf ecgf=ecg;


////-----------    raw derivative filter coefficients (7ms before and after, 9ms in the middle)
    //int nu=ceil(float(0.007)*float(fs));
    //int nz=int(floor(float(0.009)*float(fs)/float(2)))*2+1;
    int nu = ceil(0.007f * fs);
    int nz = round(0.009f * fs / 2.0f) * 2 + 1;
    MatrixXf b=MatrixXf ::Zero(2*nu+nz,1);
    b.topRows(nu).setOnes();
    b.bottomRows(nu).array()=-1;
    int delay=int(floor(float(b.size())/float(2)));

////-----------    compute the derivative signal

    MatrixXf ecgfx(ndt+2*delay,ns);
    ecgfx.middleRows(delay,ndt)=ecgf;
    ecgfx.topRows(delay)=se.row(0).replicate(delay,1);
    ecgfx.bottomRows(delay)=se.row(ndt-1).replicate(delay,1);

    MatrixXf decgr_tmp=MatrixXf::Zero(se.rows()+2*delay,se.cols());
    MatrixXf z(0,1);
    MatrixXf a(1,1);
    a<<1;
    for(int i=0;i<ns;i++){
        decgr_tmp.col(i)=filter1(b,a,ecgfx.col(i),z);
    }

    MatrixXf decgr=decgr_tmp.bottomRows(ndt);
    MatrixXf adecg=decgr.array().abs();





////-----------    chose the best mother ecg channel
    //int w8=8*fs;
    //int w2=2*fs;
    //int w02=floor(float (0.2)*float (fs));
    MatrixXf mD8=MatrixXf::Zero(ns,1);
    MatrixXf mD2=MatrixXf::Zero(ns,1);
    MatrixXf mD02=MatrixXf::Zero(ns,1);

////mQRS??2 s?????????????????  ???0.2 s????????????????  ??????????????????  ??????????????
////????????????mecg??  ??????  8??????????????????2???????
////???????+RR???
    for(int i=0;i<ns;i++){
        mD8(i,0)=meanMaxSc(adecg.col(i),w8,0,5);

        mD2(i,0)=meanMaxSc(adecg.col(i),w2,0,5);

        mD02(i,0)=meanMaxSc(adecg.col(i),w02,0,1);

    }
#ifdef FECGQRSMDet_LOG_ON
    DEBUG("for right");
#endif
    MatrixXf qualFact=mD2.array()/(mD02.array()+mD8.array());

    MatrixXi ics(ns,1);
    for(int i=0;i<ics.size();i++){
        ics(i,0)=i;
    }

    quicksort(qualFact,ics,0,ns-1,0);

    qualFact.resize(0,0);
    //??????????????
    indexm=ics(0,0);

    MatrixXf ecg1=ecg.col(ics(0,0));
    MatrixXf decg1=decgr.col(ics(0,0));
    MatrixXf adecg1_tmp=adecg.col(ics(0,0));

    ecg.resize(0,0);
    decgr.resize(0,0);
    adecg.resize(0,0);

////  The absolute value of the raw derivative signal was filtered by
////  a forward-backward  Butterworth bandpass filter (6.3-16.Hz).

    //butter????
    //butter(1,wn,b,a);
    Matrix<float,3,1> b1;
    Matrix<float,3,1> a1;
    // 修改滤波器参数以增强高频响应
    // b1 << 0.205831782707454f, 0.0f, -0.205831782707454f; // 增加增益 //200Hz
    // a1 << 1.0f, -1.76621665824339f, 0.788336434585093f;  // 保持中心频率10Hz，增加带宽
    b1 << 0.160200350887737f, 0.0f, -0.160200350887737f; // 250Hz
    a1 << 1.0f, -1.626198300096240f,0.679599298224527f;  // 保持中心频率10Hz，增加带宽
    

    MatrixXf adecg1=filtfilt(b1,a1,adecg1_tmp);
//    cout<<"adecg1::"<<adecg1.topRows(10)<<endl;
//    cout<<"decg1::"<<decg1.topRows(10)<<endl;
    int npx=fs;
    MatrixXf decg1x=MatrixXf::Zero(decg1.rows()+2*npx,1);
    decg1x.middleRows(npx,decg1.rows())=decg1;
    MatrixXf adecg1x=MatrixXf::Zero(adecg1.rows()+2*npx,1);
    adecg1x.middleRows(npx,adecg1.rows())=adecg1;

////    % --- QRS detection -----
////    %  QRSref    (reference point, max signed derivative )
    float pth=0.45;
    MatrixXi qrsRef=QRSdetectorM(adecg1x,decg1x,fs,pth,0.85,1);
#ifdef FECGQRSMDet_LOG_ON
    DEBUG("QRSdetectorM right");
#endif
    qrsRef=qrsRef.array()-npx;
#ifdef FECGQRSMDet_LOG_ON
    DEBUG("FecgQRSmDet end");
#endif
    return qrsRef;
}

#include "FecgQRSmDet.h"
#include "constant.h"
/**
 * @param vadx ???????????????
 * @param vdx ?????????
 * @param fs ???????????2000???????1000??
 * @param pth ?????????
 * @param RRts ????????RR??????
 * @param pmQT
 * @return ?????????????QRs��??
 * @author lidongfang
 * @update 2023/11/1
 * */
MatrixXi QRSdetectorM( Ref<MatrixXf> vadx,Ref< MatrixXf> vdx,int fs, float pth, float RRts,int pmQT ){

    float sqRRts = sqrtf(RRts);
    float QTlen=float (0.42)*sqRRts;

    int QRSd=int(round((float(0.05)+float (0.25)*sqRRts)* float(fs)));
    int maskQT=int((round(float(0.07)+ float(pmQT)* float(QTlen))*float(fs)));
    float rthT=2.4;
//    int nsp=int(round(float(0.15)* float(sqRRts)* float(fs)));
    int nsd=int(round(float(0.078)* float(sqRRts)* float(fs)));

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
                    if(RRsm<RRts* float(0.4)||RRsm>RRts* float(2.5)){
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
 * @return ??????????????????QRS????��??
 * @author LiDongFang
 * @update 2023/11/7
*/
MatrixXi FecgQRSmDet(const MatrixXf &se , int fs ,int &indexm){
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
#ifdef OFFLINE_LOG_ON
    DEBUG("FecgQRSmDet begin");
#endif
////-----------    ?????
    int ndt=se.rows();
    int ns=se.cols();
    MatrixXf x(ndt,ns);
    for(int i=0;i<ns;i++){
        x.col(i)=(se.col(i).array()-se.col(i).mean())/Std1(se.col(i));
    }
#ifdef OFFLINE_LOG_ON
    DEBUG("for right");
#endif
    MatrixXf ecg=x;
    MatrixXf ecgf=ecg;

////-----------    raw derivative filter coefficients (7ms before and after, 9ms in the middle)
    /*
     * XXX:
     *  nu �̶�ֵ
     *  nz �̶�ֵ
     *  b һά����
     *  delay �̶�ֵ
     */
    int nu=ceil(float(0.007)*float(fs));
    int nz=int(floor(float(0.009)*float(fs)/float(2)))*2+1;
    MatrixXf b=MatrixXf ::Zero(2*nu+nz,1);
    b.topRows(nu).setOnes();
    b.bottomRows(nu).array()=-1;
    int delay=int(floor(float(b.size())/float(2)));

////-----------    compute the derivative signal
    /*
     * XXX��
     *  ecgfx Ҳ�Ǿ�����չ�ľ���ͷ����β�����ǲ�ֵ�ģ��м��Ǿ���������ֵ
     */
    MatrixXf ecgfx(ndt+2*delay,ns);
    ecgfx.middleRows(delay,ndt)=ecgf;
    ecgfx.topRows(delay)=se.row(0).replicate(delay,1);
    ecgfx.bottomRows(delay)=se.row(ndt-1).replicate(delay,1);

    //XXX decgr_tmp�Ǿ����˲����ֵ���ܷ��Ż�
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
    int w8=8*fs;
    int w2=2*fs;
    int w02=floor(float (0.2)*float (fs));
    MatrixXf mD8=MatrixXf::Zero(ns,1);
    MatrixXf mD2=MatrixXf::Zero(ns,1);
    MatrixXf mD02=MatrixXf::Zero(ns,1);

////mQRS??2 s?????????????????��???0.2 s????????????????��??????????????????��??????????????
////????????????mecg??��??????��8??????????????????2???????
////???????+RR???
    for(int i=0;i<ns;i++){
        //TODO�� ����զ�Ż� �� meanMaxSc ɶ���ã�����
        mD8(i,0)=meanMaxSc(adecg.col(i),w8,0,5);

        mD2(i,0)=meanMaxSc(adecg.col(i),w2,0,5);

        mD02(i,0)=meanMaxSc(adecg.col(i),w02,0,1);

    }
#ifdef OFFLINE_LOG_ON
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
    b1<<0.105831782707454,0,-0.105831782707454;
    a1<<1,-1.76621665824339,0.788336434585093;
    //filtfilt????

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
#ifdef OFFLINE_LOG_ON
    DEBUG("QRSdetectorM right");
#endif
    qrsRef=qrsRef.array()-npx;
#ifdef OFFLINE_LOG_ON
    DEBUG("FecgQRSmDet end");
#endif
    return qrsRef;
}





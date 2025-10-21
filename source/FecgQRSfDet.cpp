#include "FecgQRSfDet.h"
#include "constant.h"
#include "offline.h"

/**
 *matlabһЩ   ú   ת  
 * @author lidongfang
 * @update 2023/11/17
 * */
////type=0,Ĭ       type=1, Զ      䣬    Ϊb      10 15 20 25 30      ÿ       ڵ xԪ ص   Ŀ
const float MIN_HR = 20.0f;   // 最低心率 (bpm)
const float MAX_HR = 300.0f;  // 最高心率 (bpm)
const float DEFAULT_HR = 80.0f; // 默认心率 (bpm)

float clamp(float value, float min_val, float max_val) {
    return std::max(min_val, std::min(value, max_val));
}

MatrixXi hist(const MatrixXf &x,Ref<MatrixXf> b,int type){
    if(type==0) {
        float step = (x.maxCoeff() - x.minCoeff()) / float(10);
        float tmp = x.minCoeff() + step / float(2);
        for (int i = 0; i < 10; i++) {
            b(i, 0) = tmp + float(i) * step;
        }
        MatrixXi num = MatrixXi::Zero(10, 1);
        for (int i = 0; i < x.rows(); i++) {
            if (x(i, 0) == x.minCoeff()) {
                num(0, 0)++;
            } else if (x(i, 0) == x.maxCoeff()) {
                num(9, 0)++;
            } else {
                int j = floor((x(i, 0) - x.minCoeff()) / step);
                num(j, 0)++;
            }
        }
        return num;
    }else if(type==1){
        float step=(b(b.size()-1,0)-b(0,0))/float(b.size()-1);
        MatrixXi num = MatrixXi::Zero(b.size(), 1);
        for (int i = 0; i < x.rows(); i++) {
            if(x(i,0)<=b(0,0)-step/float(2)){
                num(0,0)+=1;
            }else if(x(i,0)>=b(b.size()-1,0)+step/float (2)){
                num(num.size()-1,0)+=1;
            }else{
                int j = floor((x(i, 0) - b(0,0)+step/float (2)) / step);
                num(j, 0)++;
            }
        }
        return num;
    }else{
        printf("error,type must be 0 or 1");
        exit(-1);
    }
}

MatrixXf lpc(const MatrixXf &x,int N){
    float row=float(2*x.rows())-1;
    int par=int(ceil(log2(row)));
    par=pow(2,par);

    MatrixXcd y(par, 1);
    MatrixXcd x1=MatrixXcd ::Zero(par,1);
    x1.topRows(x.rows())=x.cast<double>();
    fftw_plan plan = fftw_plan_dft_2d(1,par, (fftw_complex *) x1.data(), (fftw_complex*)y.data(), FFTW_FORWARD, FFTW_ESTIMATE);
    fftw_execute(plan);
    MatrixXcd y_temp(par,1);
    y_temp.real()=y.cwiseAbs2().real();
    y_temp.imag().setZero();
    MatrixXcd R1(par,1);
    fftw_plan inv_plan = fftw_plan_dft_2d(1,par,(fftw_complex *)y_temp.data(), (fftw_complex *)R1.data(), FFTW_BACKWARD, FFTW_ESTIMATE);
    fftw_execute(inv_plan);

#ifdef FecgQRSfDet_LoG_ON
    cout<<"R1:"<<R1<<endl;
#endif
    fftw_destroy_plan(plan);
    fftw_destroy_plan(inv_plan);
    y.resize(0,0);

    ////levinson
    MatrixXf R=R1.real().cast<float>();
    R=R/(x.rows()*x.rows());

    MatrixXf k=MatrixXf ::Zero(N+1,R.cols());
    MatrixXf temp_a=MatrixXf ::Zero(N,1);
    MatrixXf temp_E=MatrixXf ::Zero(1,R.cols());
    MatrixXf temp_A=MatrixXf ::Zero(N,R.cols());
    MatrixXf temp_auf=MatrixXf ::Zero(1,N);

    for(int i=0;i<R.cols();i++){
        MatrixXf temp_r=R.block(1,i,N,1);
        temp_a(0,0)=-R(0,i);
        float temp_k=-R(0,i);
        k(0,i)=temp_k;
        float temp_j=R(0,i);
#ifdef FecgQRSfDet_LoG_ON
        cout<<"temp_r:"<<temp_r<<endl;
        cout<<"temp_k:"<<temp_k<<endl;
        cout<<"temp_j:"<<temp_j<<endl;
#endif
        for(int l=1;l<=N;l++){
            float temp_kprod=0;
            for(int j=1;j<=l-1;j++) {
                if (l == 1) {
                    break;
                } else {
                    temp_auf(0, j - 1) = temp_a(j - 1, 0);
                    temp_kprod = temp_kprod + temp_a(j - 1, 0) * temp_r(l - j - 1, 0);
                }
            }
            temp_k =  -(temp_r(l-1)+temp_kprod)/temp_j;
#ifdef FecgQRSfDet_LoG_ON
            cout<<"temp_k:"<<temp_k<<endl;
#endif
            temp_j = (1-(temp_k*temp_k))*temp_j;
            for(int idx=1;idx<=l-1;idx++){
                if (l == 1) {
                    break;
                } else {
                    temp_a(idx-1,0) = temp_auf(idx-1) + (temp_k*temp_auf(l-idx-1));
#ifdef FecgQRSfDet_LoG_ON
                    cout<<"temp_a:"<<temp_a<<endl;
                    cout<<"idx:"<<idx<<endl;
                    cout<<"l:"<<l<<endl;
                    cout<<"temp_auf:"<<temp_auf<<endl;
#endif
                }
            }

            temp_a(l-1,0)=temp_k;
            k(l,i)=temp_k;
        }
        temp_E(i)=temp_j;
        temp_A.col(i)=temp_a;
    }
    //MatrixXf K=k.bottomRows(k.rows()-1);
    MatrixXf A=MatrixXf ::Ones(1+temp_A.rows(),R.cols());
    A.bottomRows(temp_A.rows())=temp_A;
#ifdef FecgQRSfDet_LoG_ON
    cout<<"temp_A:"<<temp_A<<endl;
    cout<<"A:"<<A<<endl;
#endif
    return A;
}


/**
 * @author lidongfang
 * @update 2023/11/17
 * */
cmpRes QRSdet_ann_cmp(const MatrixXf &qrsD,const MatrixXf &qrsA,float diffMax){
    int nqrsA=qrsA.size();
    int nqrsD=qrsD.size();
    VectorXf qrsA_TP=VectorXf ::Zero(nqrsA);
    VectorXf qrsA_diff=VectorXf ::Zero(nqrsA);
    int nTP=0;int nFN=0;
    for(int i=0;i<nqrsA;i++) {
        int TP = 0;
        float qrsAi = qrsA(i,0);
        int iQs = -1;
        int iQp = -1;
        float diffQPs;
        for (int i = 0, j = 0, k = 0; i < nqrsD; i++) {
            if (qrsD(i, 0) > qrsAi) {
                if (k == 0) {
                    iQs = i;
                    k = 1;
                }
            } else {
                iQp = i;
            }
        }
        if (iQs != -1) {
            float qrsDis = qrsD(iQs,0);
            diffQPs = qrsDis - qrsAi;
            if (diffQPs <= diffMax) {
                TP = 1;
                qrsA_TP(i) = qrsDis;
                qrsA_diff(i) = diffQPs;
            }
        }
        if (iQp != -1) {
            float qrsDip = qrsD(iQp,0);
            float diffQPp = qrsAi - qrsDip;
            if (diffQPp <= diffMax && diffQPp <= diffQPs){
                TP=1;
                qrsA_TP(i)=qrsDip;
                qrsA_diff(i)=-diffQPp;
            }
        }
        if(TP)
            nTP+=1;
        else
            nFN+=1;
    }
    int nFP=int (max(0,float (nqrsD-nTP)));

    cmpRes cmpres;
    cmpres.nTP=nTP;
    cmpres.nFN=nFN;
    cmpres.nFP=nFP;

    return cmpres;
}


MatrixXf QRSdetectorF1(Ref<MatrixXf> vadx,Ref<MatrixXf>vdx,int fs,float pth,float RRts,float pmQT){
        float hr = 60.0f / RRts; // 当前心率 (bpm)
    float hr_ratio = clamp(hr / DEFAULT_HR, 0.4f, 3.75f); // 心率比率 (0.4-2.5)
    
    // 动态参数调整
    float sqRRts = sqrtf(RRts);
    
    // 支持低心率：延长QT间期上限
    float QTlen = clamp(0.42f * sqRRts, 0.20f, 0.50f);
    
    // 动态QRS宽度计算
    float qrs_width = clamp(0.05f + 0.25f * sqRRts, 0.02f, 0.18f);
    int QRSd = round(qrs_width * fs);
    
    // 动态不应期设置
    float refractory = clamp(0.07f + pmQT * QTlen, 0.10f, 0.40f);
    int maskQT = round(refractory * fs);
    
    // 噪声抑制窗口
    float nsd_factor = clamp(0.078f * sqRRts, 0.03f, 0.15f);
    int nsd = round(nsd_factor * fs);
    
    // 自适应阈值参数 - 根据心率调整
    float rthT = clamp(2.4f * hr_ratio, 1.2f, 4.5);
    
    // 其余原有代码保持不变...
    float RRtc = fs * RRts;
    int nqappr = max(1, (int)floor(1.2f * vadx.size() / RRtc));

    //int maskQT=int((round(float(0.07)+ float(pmQT)* float(QTlen))*float(fs)));
//    int nsp=int(round(float(0.15)* float(sqRRts)* float(fs)));

    MatrixXf QRSref=MatrixXf ::Zero(nqappr,1);
    MatrixXf inizio=MatrixXf ::Zero(nqappr,1);
    MatrixXf vimaxd =MatrixXf ::Zero(nqappr,1);
    MatrixXf fine=MatrixXf ::Zero(nqappr,1);

    int isai=int (float(1.5)*float (fs));
    int fsai=int (min(vadx.size(),floor(float(60) *RRtc)));
    int w2=floor(float(2)*RRtc);
    float mD2=meanMaxSc(vadx.middleRows(isai-1,fsai-isai+1),w2,1,1);

    float meaD=mD2;
    float th=pth*meaD;

    float minD,maxD;
    mimaxsc(vdx.middleRows(isai-1,fsai-isai+1),1,1,minD,maxD);
    MatrixXf vsdx;
    if(maxD>-minD*float(1.1))
        vsdx=vdx;
    else
        vsdx=-vdx;

    int jq=1;
    int QRS=0;
    float maxd=0;
    int imaxd=1;
//    float RRcm=RRtc;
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
                int imaxs,imaxs1;
                vsdx.middleRows(int(max(float (iinizio),1.0))-1,int(min(float(ifine),float(vsdx.size())))-int(max(float (iinizio),1.0))+1).maxCoeff(&imaxs,&imaxs1);
                QRSref(jq-1,0)=int(max(float(iinizio),1))-1+imaxs;
                meaD=float (0.97)*meaD+float (1-0.97)*maxdc;
                th=pth*meaD;
                QRS=0;
                jq+=1;
            }else if(vadxi>maxd){
                imaxd=i;
                maxd=vadxi;
            }
        }else if(vadxi>th){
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



MatrixXf QRSdetectorF2(Ref<MatrixXf>vadx,Ref<MatrixXf>vdx,int fs,float pth ,float RRst,float RRsi,float lensi,int fb){
//    cout<<"vdx::"<<vdx<<endl;
    float hr = 60.0f / RRsi; // 当前心率 (bpm)
    float hr_ratio = clamp(hr / DEFAULT_HR, 0.4f, 3.75f); // 心率比率 (0.4-2.5)
    
    // 动态参数调整
    float sqRRsi = sqrtf(RRsi);
    
    // 窗口大小参数 - 根据心率比率调整
    float wleftRatio = clamp(0.3f * hr_ratio, 0.1f, 0.4f);
    float wrightRatio = clamp(0.8f * hr_ratio, 0.5f, 1.2f);
    
    int wleft = round(wleftRatio * RRst * fs);
    int wright = round(wrightRatio * RRst * fs);
    
    // 边界窗口大小 - 根据心率比率调整
    float wleftcRatio = clamp(0.02f * hr_ratio, 0.01f, 0.04f);
    float wrightcRatio = clamp(0.02f * hr_ratio, 0.01f, 0.04f);
    
    int wleftc = round(wleftcRatio * RRst * fs);
    int wrightc = round(wrightcRatio * RRst * fs);
    
    // 其余原有代码保持不变...
    float RRci = fs * RRsi;
    float lenci = lensi * fs;

    int m=5;
    float mu=0.01;
    float alp=mu/float(10);
#ifdef FecgQRSfDet_LoG_ON
    cout<<"error 283"<<endl;
#endif

    int nqrsMap=int(ceil(float(vdx.size())/RRci))*2;
    MatrixXf QRSref=MatrixXf ::Zero(nqrsMap,1);
    MatrixXf RRcVz=MatrixXf ::Zero(nqrsMap,1);
    float wleftAmi=0.2;float wrightAmi=0.2;

    int isai=1;
    int fsai=int(min(float(vadx.size()),round(max(float(4)*RRci,lenci))));

    int w2=floor(float(2)*RRci);
    float mD2=meanMaxSc(vadx.middleRows(isai-1,fsai-isai+1),w2,float(0.5),float(0.5));
    float meaD=mD2;
    float th=pth*meaD;
#ifdef FecgQRSfDet_LoG_ON
    cout<<"error 301"<<endl;
#endif
    float minD=0,maxD=0;
    MatrixXf vsdx=MatrixXf ::Zero(1,1);
    mimaxsc(vdx.middleRows(isai-1,fsai-isai+1),1,1,minD,maxD);
    if(fb) {
        if (minD < -maxD * 1.1)
            vsdx = -vdx;
        else
            vsdx = vdx;
    }else{
        if (maxD > -minD * 1.1)
            vsdx = vdx;
        else
            vsdx = -vdx;
    }
//    cout<<vsdx.size()<<endl;
    int j=1;
    float RRsm=RRsi;
    float RRcm=RRsm*float(fs);
    float RRest=RRcm;
    int QRSrefj=1;
    float maxs=0;
    int imaxs=0;
    MatrixXf weightw=MatrixXf ::Zero(1,1);
    MatrixXf w=MatrixXf ::Zero(1,1);
    int flag=0;
#ifdef FecgQRSfDet_LoG_ON
    cout<<"error 329"<<endl;
    DEBUG("vdx.rows(): "<<vdx.rows());
#endif
    while (QRSrefj<=vdx.rows()){
        if(j-1>=QRSref.size()){
            // DEBUG("QRSdetectorF2 is wrong!!!!");
            return MatrixXf::Zero(0,0);
        }
        if(flag++>100){
            break;
        }
#ifdef FecgQRSfDet_LoG_ON
        cout<<"dset2::"<<QRSrefj<<endl;
#endif
        int QRSrefjlmi=int(max(QRSrefj-wleft,1));
        int QRSrefjrma=int(min(float(QRSrefj+wright),float(vsdx.rows())));
#ifdef FecgQRSfDet_LoG_ON
        if (QRSrefjrma<-21474827)
            int stop = 1;
        cout<<"error 332 "<<"jlmi: "<<QRSrefjlmi<<" jrma: "<<QRSrefjrma<<" max: "<<QRSrefj-wleft<<" min1: "<<QRSrefj+wright<<" min2: "<<vdx.rows()<<" refj: "<<QRSrefj<<endl;
        cout<<" wleft: "<<wleft<<" wright: "<<wright<<endl;
#endif
        if(j>1){
            weightw=MatrixXf::Ones(wleft+wright+1,1);
            for(int k=wrightc;k<=wright;k++){
                if(weightw(wleft+k-1,0)-0.02>wrightAmi)
                    weightw(wleft+k,0)= weightw(wleft+k-1,0)- 0.002;
                else
                    weightw(wleft+k,0)= weightw(wleft+k-1,0);
            }
            for(int k=wleftc;k<=wleft;k++){
                if(weightw(wleft-k+1,0)-0.02>wleftAmi)
                    weightw(wleft-k,0)= weightw(wleft-k+1,0)- 0.002;
                else
                    weightw(wleft-k,0)= weightw(wleft-k+1,0);
            }
//            cout<<"resize error 346:"<<QRSrefjrma-QRSrefjlmi+1<<" original size: "<<wleft+wright+1<<endl;
            weightw.conservativeResize(QRSrefjrma-QRSrefjlmi+1,1);
            int imaxs1=0;
            imaxs=0;
            maxs=(weightw.array()*vsdx.middleRows(QRSrefjlmi-1,QRSrefjrma-QRSrefjlmi+1).array()).maxCoeff(&imaxs,&imaxs1);
#ifdef FecgQRSfDet_LoG_ON
            cout<<"err 354"<<"vsdx size"<<vsdx.rows()<<" "<<vsdx.cols()<<" imaxs:"<<imaxs<<endl;
            DEBUG("  DEBUG if");
#endif
//            cout<<"vsdx0"<<vsdx.middleRows(QRSrefjlmi-1,QRSrefjrma-QRSrefjlmi+1)<<endl;
        }else{
            weightw=MatrixXf::Ones(wleft+wright+1,1);
            for(int k=wrightc;k<=wright;k++){
                if(weightw(wleft+k-1,0)-0.02>wrightAmi)
                    weightw(wleft+k,0)= weightw(wleft+k-1,0)- 0.002;
                else
                    weightw(wleft+k,0)= weightw(wleft+k-1,0);
            }
#ifdef FecgQRSfDet_LoG_ON
            cout<<"resize error 364:"<<QRSrefjrma-QRSrefjlmi+1<<" original size: "<<wleft+wright+1<<endl;
            DEBUG("  DEBUG if");
#endif
            weightw.conservativeResize(QRSrefjrma-QRSrefjlmi+1,1);
            int imaxs1=0;
            imaxs=0;
            maxs=(weightw.array()*vsdx.middleRows(QRSrefjlmi-1,QRSrefjrma-QRSrefjlmi+1).array()).maxCoeff(&imaxs,&imaxs1);
#ifdef FecgQRSfDet_LoG_ON
            cout<<"err 369"<<"vsdx size"<<vsdx.rows()<<" "<<vsdx.cols()<<" imaxs:"<<imaxs<<endl;
#endif
        }
        if(maxs>th*weightw(imaxs,0)){
            QRSrefj=QRSrefjlmi-1+imaxs;
#ifdef FecgQRSfDet_LoG_ON
            cout<<"err 373  QRSrefj:"<<QRSrefj<<endl;
            cout<<"j:"<<j<<endl;
            cout<<weightw.rows()<<"  QRSref "<<QRSref.size()<<endl;
            DEBUG("QRSrefj  "<<QRSrefj<<"   vdx.rows()  "<<vdx.rows());
#endif
            QRSref(j-1,0)=QRSrefj;
            float sz2=0;
            float RRczest=0;
#ifdef FecgQRSfDet_LoG_ON
            DEBUG("  DEBUG if");
#endif
            MatrixXf RRcVzj=MatrixXf ::Zero(1,1);
            float RRcmp=0;
#ifdef FecgQRSfDet_LoG_ON
            DEBUG("  before if");
#endif
            if(j>1){
                float RRcj=QRSref(j-1,0)-QRSref(j-2,0);
                RRcmp=RRcm;
                float RRczj=RRcj-RRcmp;
                RRcVz(j-1,0)=RRczj;
#ifdef FecgQRSfDet_LoG_ON
                cout<<"err 384"<<endl;
                cout<<"RRcj:"<<RRcj<<endl;
                cout<<"RRcmp:"<<RRcmp<<endl;
                cout<<"RRczj:"<<RRczj<<endl;
#endif
                RRcm=RRcmp+float(0.05)*sign(RRczj)*min(abs(RRczj),float(0.05)*RRcmp);
                RRsm=RRcm/float(fs);
                if(RRsm<RRst*float (0.5)||RRsm>RRst*float(2.5)){
                    RRsm=RRst;
                    RRcm=RRsm*float (fs);
                }
                wleft = int(round(float(0.3)*RRsm*float(fs)));
                wright = int(round(float(0.8)*RRsm*float(fs)));
                wleftc= int(round(float(0.02)*RRsm*float(fs)));
                wrightc= int(round(float(0.02)*RRsm*float(fs)));
                RRest=RRcm;
#ifdef FecgQRSfDet_LoG_ON
                cout<<"err 395 RRcVz size "<<RRcVz.rows()<<endl;
#endif
                if(j==m+1){
                    RRcVzj=RRcVz.middleRows(1,m);
#ifdef FecgQRSfDet_LoG_ON
                    cout<<"err 398"<<endl;
                    cout<<"RRcVz:"<<RRcVz<<endl;
                    cout<<"RRcVzj:"<<RRcVzj<<endl;
#endif
                    MatrixXf a=lpc(RRcVzj,m);//////////debug
                    w=(-1*a(seq(a.rows()-1,1,fix<-1>),0));
//                    MatrixXf RRczest1=w*RRcVzj;
#ifdef FecgQRSfDet_LoG_ON
                    DEBUG("RRcVz:"<<RRcVz);
                    cout<<"RRcVzj:"<<RRcVzj<<endl;
                    cout<<"RRczest:"<<RRczest<<endl;
                    cout<<"lpc:"<<lpc<<endl;
                    cout<<"a:"<<a<<endl;
#endif
                    RRczest=(w.transpose()*RRcVzj)(0,0);////////////
#ifdef FecgQRSfDet_LoG_ON
                    cout<<"RRczest:"<<RRczest<<endl;
                    cout<<"w.transpose():"<<w.transpose()<<endl;
                    cout<<"RRcVzj:"<<RRcVzj<<endl;
                    cout<<"(w.transpose()*RRcVzj)(0,0):"<<(w.transpose()*RRcVzj)(0,0)<<endl;
#endif
                    RRest=RRcmp+RRczest;
                    sz2=((RRcVzj.transpose()*RRcVzj)/m)(0,0);
                }else if(j>m+1){
#ifdef FecgQRSfDet_LoG_ON
                    cout<<"err 408"<<endl;
#endif
                    sz2+=alp*sign(RRczj*RRczj-sz2)*min(RRczj*RRczj-sz2,sz2);
                    float cp=float(0.01)*sz2;
                    float er=RRczj-RRczest;
                    RRcVzj=RRcVz.middleRows(j-m,m);
                    if(er*er<0.5*sz2){
                        w=w.array()+(2*mu/(cp+(RRcVzj.transpose()*RRcVzj)(0,0)))*er*RRcVzj.array();
                    }else{
                        w=0.97*w;
                    }
#ifdef FecgQRSfDet_LoG_ON
                    DEBUG("RRcVz:"<<RRcVz);
                    DEBUG("RRcVzj:"<<RRcVzj);
                    DEBUG("RRczest:"<<RRczest);
                    DEBUG("cp:"<<cp);
                    DEBUG("er:"<<er);
#endif
                    RRczest=(w.transpose()*RRcVzj)(0,0);
#ifdef FecgQRSfDet_LoG_ON
                    DEBUG("RRczest:"<<RRczest);
                    DEBUG("w.transpose():"<<w.transpose());
                    DEBUG("RRcVzj:"<<RRcVzj);
                    DEBUG("(w.transpose()*RRcVzj)(0,0):"<<(w.transpose()*RRcVzj)(0,0));
#endif
#ifdef FecgQRSfDet_LoG_ON
                    if (isnan(RRczest)){
                        cout<<"RRczest:"<<RRczest<<endl;
                        cout<<"w.transpose():"<<w.transpose()<<endl;
                        cout<<"RRcVzj:"<<RRcVzj<<endl;
                        cout<<"(w.transpose()*RRcVzj)(0,0):"<<(w.transpose()*RRcVzj)(0,0)<<endl;
                    }
#endif
                    if(abs(RRczest)>0.03*RRcmp){
#ifdef FecgQRSfDet_LoG_ON
                        cout<<"RRczest:"<<RRczest<<endl;
#endif
                        RRczest=sign(RRczest)*float(0.03)*RRcmp;
#ifdef FecgQRSfDet_LoG_ON
                        cout<<"RRczest:"<<RRczest<<endl;
#endif
                    }

                    RRest=RRcmp+RRczest;
                }
            }
            if (isnan(RRest)){
                int stop =1;
                QRSref.resize(0,0);
                return QRSref;
            }
#ifdef FecgQRSfDet_LoG_ON
            DEBUG("err 424 RRest: "<<round(RRest)<<" refj : "<<QRSrefj);
            cout<<"RRczest:"<<RRczest<<endl;
            cout<<"RRcmp:"<<RRcmp<<endl;
#endif
            QRSrefj=QRSrefj+int(round(RRest));
            j+=1;
        }else{
#ifdef FecgQRSfDet_LoG_ON
            cout<<"err 428 jlmi"<<QRSrefjlmi<<" imaxs: "<<imaxs<<" wleft: "<<wleft<<endl;
#endif
            QRSrefj=QRSrefjlmi+imaxs+wleft;
        }
    }
    if(j>1) {
#ifdef FecgQRSfDet_LoG_ON
        cout << "resize error 420:" << j << " original size: " << QRSref.rows() << endl;
#endif
        QRSref.conservativeResize(j - 1, 1);
    }else
        QRSref.resize(0,0);

    return QRSref;
}

/**
 *
 * @param x0      ׻     Q ͽ      w  õ   Դ ź 
 * @param qrsM ĸ  QRS  λ  
 * @param fs  ڲ   Ƶ  2000   ڲ ǰΪ1000  
 * @return     ̥   ĵ QRS  λ  
 * @author lidongfang
 * @update 2023/11/17
 * */
MatrixXf FecgQRSfDet(const MatrixXf &x0,int fs,const MatrixXf &qrsM,int &indexm){
//    if (x0.cols() != REFER_NUM){
//        cout<<"FecgQRSfDet error :input data size is wrong!"<<endl;
//        cout<<"input data size is:("<<x0.rows()<<","<<x0.cols()<<")"<<endl;
////        cout<<"(WINDOW_SIZE,CHANNELS) is:("<<WINDOW_SIZE*INTER<<","<<REFER_NUM<<")"<<endl;
//        return MatrixXf::Zero(0,0);
//    }
    int w8 = 8 * fs;
    w8 = clamp(w8, 1 * fs, 15 * fs); // 限制在1-20秒
    
    int w2 = 2 * fs;
    w2 = clamp(w2, round(0.3f * fs), 5 * fs); // 限制在0.5-6秒
    
    int w02 = round(clamp(0.15f * fs, 0.05f * fs, 0.3f * fs)); // 限制在0.05-0.3秒
    
    // 滤波器参数调整
    int nu = ceil(clamp(0.007f * fs, 0.003f * fs, 0.015f * fs)); // 限制在0.003-0.015秒
    int nz = round(clamp(0.009f * fs / 2.0f, 0.002f * fs, 0.02f * fs)) * 2 + 1; // 限制在0.002-0.02秒
    if(!x0.any() || (x0.array().isNaN().any())){
        cout<<"FecgQRSfDet error :input data is all 0 or nan!"<<endl;
        return MatrixXf::Zero(0,0);
    }
    if(!qrsM.any()){
        cout<<"FecgQRSfDet error :input qrsM is all 0!"<<endl;
        return MatrixXf::Zero(0,0);
    }
    if(fs!=FS*INTER){
        cout<<"FecgQRSfDet error :input fs*inter is not FS*inter!"<<endl;
        cout<<"input*inter fs is:"<<fs<<endl;
        cout<<"FS*inter is:"<<FS*INTER<<endl;
        return MatrixXf::Zero(0,0);
    }

#ifdef FecgQRSfDet_LoG_ON
    cout<<"start fdet"<<endl;
#endif

    int ndt=x0.rows();
    int ns=x0.cols();
    MatrixXf qrsMs=qrsM.array()/fs;
    MatrixXf  x=MatrixXf::Zero(ndt,ns);
    for(int i=0;i<x0.cols();i++){
        x.col(i)=(x0.col(i).array()-x0.col(i).mean())/Std1(x0.col(i));
    }
    MatrixXf  ecg=x;



    ////-----------    raw derivative filter coefficients (7ms before and after, 9ms in the middle)
    MatrixXf b=MatrixXf ::Zero(2*nu+nz,1);
    b.topRows(nu).array()=1;
    b.bottomRows(nu).array()=-1;
    int delay=floor(float(b.size())/float(2));

    ////-----------    compute the derivative signal

    MatrixXf  ecgfx=MatrixXf::Zero(ndt+2*delay,ns);
    ecgfx.topRows(delay)=ecg.row(0).replicate(delay,1);
    ecgfx.middleRows(delay,ndt)=ecg;
    ecgfx.bottomRows(delay)=ecg.row(ndt-1).replicate(delay,1);


    MatrixXf decgr_tmp=MatrixXf::Zero(ndt+2*delay,ns);
    //     õ  ӳ z       С  0
    MatrixXf z(0,1);
    MatrixXf a(1,1);
    a<<1;
    for(int i=0;i<ns;i++){
        decgr_tmp.col(i)=filter1(b,a,ecgfx.col(i),z);
    }

    MatrixXf decgr=decgr_tmp.bottomRows(ndt);

    Matrix<float,3,1> b1;
    Matrix<float,3,1> a1;
    //b1<<0.0542813843322932,0,-0.0542813843322932;
    //a1<<1,-1.89012920666284,0.891437231335414;
    //b1<<0.022423309887149,0,-0.022423309887149;
    //a1<<1,-1.954937224497813,0.955153380225703;
    b1<<0.193599605930034,0,-0.193599605930034;
    a1<<1,-1.532373232577131,0.612800788139932;

//    MatrixXf  decgBp(decgr.rows(),decgr.cols());
//    for(int i=0;i<decgr.cols();i++){
//        decgBp.col(i)=filtfilt(b1,a1,decgr.col(i));
//    }
    MatrixXf adecg=decgr.array().abs();

    MatrixXf  adecgBp=MatrixXf::Zero(adecg.rows(),adecg.cols());
    for(int i=0;i<adecg.cols();i++){
        adecgBp.col(i)=filtfilt(b1,a1,adecg.col(i));
    }

    MatrixXf RRms=(diff(qrsM))/float(fs);
    QRSFS qrsFs[ns];
    QRSFS RRfs[ns];
#ifdef FecgQRSfDet_LoG_ON
    cout<<"error 523"<<endl;
#endif
    for(int ic=0;ic<ns;ic++){

        MatrixXf decgic=decgr.col(ic);
        MatrixXf adecgBpic=adecgBp.col(ic);
        float pth=0.35;
//        if(adecgBpic.all()==0){
//            cout<<"adecgbpic = 0"<<endl;
//            exit('1');
//        }
//        cout<<decgic.topRows(200)<<endl;
//        if(decgic.all()==0){
//            cout<<"decgic = 0"<<endl;
//            exit('1');
//        }
        MatrixXf qrsFp1=QRSdetectorF1(adecgBpic,decgic,fs,pth,0.45,0.8);
        if(qrsFp1.size()<3){
            qrsFs[ic].data.resize(0,0);
            RRfs[ic].data.resize(0,0);
            continue;
        }
        MatrixXf RRfs1=diff(qrsFp1)/float(fs);
//        if(RRfs1.size()==0){
//            qrsFs[ic].data.resize(0,0);
//            RRfs[ic].data.resize(0,0);
//            continue;
//        }
#ifdef FecgQRSfDet_LoG_ON
        cout<<"qrsFp1 size"<<qrsFp1.rows()<<" "<<qrsFp1.cols()<<endl;
        cout<<"err 536 "<<"RRfs1:: "<<RRfs1.rows()<<" "<<RRfs1.cols()<<endl;
        cout<<"qrsFp1::"<<qrsFp1<<endl;
#endif
        MatrixXf RRfsc11=RRfs1;
        MatrixXi index=MatrixXi::Zero(RRfs1.rows(),RRfs1.cols());
        for(int i=0;i<index.rows();i++){
            index(i,0)=i;
        }
        quicksort(RRfsc11,index,0,int(RRfs1.rows())-1,1);
        MatrixXf RRfsc1=MatrixXf ::Zero(1,1);
        ////   б         
        if(round(0.05*RRfsc11.size())<1)
            RRfsc1=RRfsc11.topRows(round(0.95*RRfsc11.size()));
        else
            RRfsc1=RRfsc11.middleRows(round(0.05*RRfsc11.size()),round(0.95*RRfsc11.size())-round(0.05*RRfsc11.size()));
        RRfsc11.resize(0,0);

        //hist    matlab         δ    vp   СΪ10
        MatrixXi nb=MatrixXi::Zero(10,1);
        MatrixXf vp=MatrixXf::Zero(10,1);
        nb=hist(RRfsc1,vp,0);
        int ibm=0;
        int minkkkkk=0;
//         ҵ RR           ΪRRst
        nb.maxCoeff(&ibm,&minkkkkk);
        float RRst=vp(ibm,0);
#ifdef FecgQRSfDet_LoG_ON
        cout<<"error 553"<<endl;
#endif
        MatrixXf adRR=diff(RRfs1).array().abs();
//        cout<<"adRR::"<<endl;
//        cout<<adRR<<endl;
        MatrixXf adRRx=MatrixXf::Zero(adRR.rows()+4,adRR.cols());
        adRRx.topRows(2)=adRR.row(0).replicate(2,1);
        adRRx.middleRows(2,adRR.rows())=adRR;
        adRRx.bottomRows(2)=adRR.row(adRR.rows()-1).replicate(2,1);
        Matrix<float,5,1> b2;
        Matrix<float,1,1> a2;
        b2<<1,1,1,1,1;
        a2<<1;
        MatrixXf mvadRR_tmp=filter1(b2,a2,adRRx,z);
//        cout<<"mvadRR_filt::"<<endl;
//        cout<<mvadRR_tmp<<endl;
        MatrixXf mvadRR = mvadRR_tmp.middleRows(4, adRR.rows());
        mvadRR_tmp.resize(0,0);

        float thad=0.4;
        int RRoklen =0;
        VectorXi isRRok(0);
        VectorXi ieRRok(0);
        int im=0;
        int flag=0;
#ifdef FecgQRSfDet_LoG_ON
        cout<<"error 577"<<endl;
#endif
        while(RRoklen==0){
            //  ֹ      ѭ  
            if(++flag>100){
                break;
            }
            for(int j=1;j<=4;j++){
                int jint=1;
                int RRokFlag=0;
                isRRok.resize(0);
                ieRRok.resize(0);
                for(int i=1;i<=mvadRR.rows();i++){
//                                       ֱ        ֱ      ʱieRRok    
                    if(RRst-0.1<RRfs1(i-1,0)&& RRfs1(i-1,0)<RRst+0.1 && mvadRR(i-1,0)<thad) {
                        if (RRokFlag == 0) {
                            RRokFlag = 1;
                            isRRok.conservativeResize(jint);
                            isRRok(jint-1) = i;
                        } else {
                            ieRRok.conservativeResize(jint);
                            ieRRok(jint-1) = i;
                        }
                    }else{
                        if(RRokFlag==1){
                            ieRRok.conservativeResize(jint);
                            ieRRok(jint-1)=i;
                            jint+=1;

                            RRokFlag=0;
                        }
                    }
                }

                if(RRokFlag==1){
                    ieRRok.conservativeResize(jint);
                    ieRRok(jint-1)=mvadRR.rows()+1;
                    RRokFlag=0;
                }

                if(isRRok.size()==0){
                    RRoklen=0;
                }else{
                    RRoklen=(ieRRok.array()-isRRok.array()).maxCoeff(&im);
                }

                if(RRoklen>5)
                    break;
                thad+=0.1;
            }
        }
        if(isRRok.size()==0||ieRRok.size()==0){
            qrsFs[ic].data.resize(0,0);
            RRfs[ic].data.resize(0,0);
            continue;
        }
#ifdef FecgQRSfDet_LoG_ON
        cout<<"error 629"<<" thad: "<<thad<<" im: "<<im<<" isrrok: "<<isRRok(im)-1<<" ierrok: "<<ieRRok(im)-1<<endl;
#endif
        float RRsmi=RRfs1.middleRows(isRRok(im)-1,ieRRok(im)-isRRok(im)+1).mean();
        RRsmi = clamp(RRsmi, 0.20f, 3.0f);
        int iqis=qrsFp1(isRRok(im)-1,0);
        int iqie=qrsFp1(ieRRok(im)-1,0);
#ifdef FecgQRSfDet_LoG_ON
        cout<<"iqis:: "<<iqis<<"iqie:: "<<iqie<<endl;
        cout<<"RRsmi:: "<<RRsmi<<endl;
        cout<<"isRRok:: "<<isRRok<<endl;
        cout<<"isRRok:: "<<isRRok<<endl;
#endif
        float sgnOklens=float(iqie-iqis)/float(fs);

////        %   --- Fetal QRS detection in backward direction starting from the end
////       %       of the identified "good" RR interval
        pth=0.2;
        MatrixXf tmp1=adecgBpic(seq(iqie-1,0,fix<-1>),0);
        MatrixXf tmp2=decgic(seq(iqie-1,0,fix<-1>),0);
        ////      Ƭ    block  ֱ    Ϊ                      ʱ    
#ifdef FecgQRSfDet_LoG_ON
//        DEBUG("QRSdetectorF2 begin:-------------   ");
#endif
        MatrixXf qrsFb=QRSdetectorF2(tmp1,tmp2,fs,pth,RRst,RRsmi,sgnOklens,1);
#ifdef FecgQRSfDet_LoG_ON
//        DEBUG("QRSdetectorF2 end:-----------    ");
#endif
        tmp1.resize(0,0);
        tmp2.resize(0,0);
        /*if(qrsFb.size()==0){
            qrsFs[ic].data.resize(0,0);
            RRfs[ic].data.resize(0,0);
            continue;
        }*/
        qrsFb=iqie-qrsFb(seq(qrsFb.rows()-1,0,fix<-1>),0).array();

////        %   --- Fetal QRS detection in forward direction starting from the beginning
////        %       of the identified "good"  RR interval
        pth=0.2;
#ifdef FecgQRSfDet_LoG_ON
//        DEBUG("QRSdetectorF2 begin:-------------   ");
        cout<<"adecgBpic.rows()-iqis+1:"<<adecgBpic.rows()-iqis+1<<endl;
        cout<<"decgic.rows()-iqis+1:"<<decgic.rows()-iqis+1<<endl;
#endif
        MatrixXf qrsFf=QRSdetectorF2(adecgBpic.bottomRows(adecgBpic.rows()-iqis),decgic.bottomRows(decgic.rows()-iqis),fs,pth,RRst,RRsmi,sgnOklens,0);/////
#ifdef FecgQRSfDet_LoG_ON
//        DEBUG("QRSdetectorF2 end:-----------    ");
#endif
        /*if(qrsFf.size()==0){
            qrsFs[ic].data.resize(0,0);
            RRfs[ic].data.resize(0,0);
            continue;
        }*/
#ifdef FecgQRSfDet_LoG_ON
        cout<<"error 652"<<endl;
#endif
        qrsFf=iqis+qrsFf.array();
        MatrixXf qrsFic=MatrixXf::Zero(1,1);
        if(qrsFb.size()==0) {
            if(qrsFf.size()==0){
                qrsFs[ic].data.resize(0,0);
                RRfs[ic].data.resize(0,0);
                continue;
            }else
                qrsFic = qrsFf;
        }else if(qrsFf.rows()==0)
            qrsFic=qrsFb;
        else{
            int ibe=-1;
            for(int i=0;i<qrsFb.rows();i++) {
                if (float(qrsFb(i, 0)) > float(qrsFf(0, 0) - 0.5 * RRst * float(fs))) {
                    ibe = i;
                    break;
                }
            }
            int ifs=-1;
            if(ibe<0){
                for(int i=0;i<qrsFf.rows();i++) {
                    if (qrsFf(i, 0) >  0.5 * RRst * float(fs)) {
                        ifs = i;
                        break;
                    }
                }
                if(ifs<0){
                    qrsFs[ic].data.resize(0,0);
                    RRfs[ic].data.resize(0,0);
                    continue;
                }else {
                    qrsFic.resize(qrsFf.rows() - ifs, 1);
                    qrsFic = qrsFf.bottomRows(qrsFf.rows() - ifs);
                }
            }else{
                for(int i=0;i<qrsFf.rows();i++) {
                    if (qrsFf(i, 0) > qrsFb(ibe, 0) + 0.5 * RRst * float(fs)) {
                        ifs = i;
                        break;
                    }
                }
                if(ifs<0){
                    if(ibe>1){
                        qrsFic.resize(ibe+1,1);
                        qrsFic.topRows(ibe+1)=qrsFb.topRows(ibe+1);
                    }
                    else{
                        qrsFs[ic].data.resize(0,0);
                        RRfs[ic].data.resize(0,0);
                        continue;
                    }
                }else{
                    qrsFic.resize(ibe+qrsFf.rows()-ifs+1,1);
                    qrsFic.topRows(ibe+1)=qrsFb.topRows(ibe+1);
                    qrsFic.bottomRows(qrsFf.rows()-ifs)=qrsFf.bottomRows(qrsFf.rows()-ifs);
                }
            }
        }
#ifdef FecgQRSfDet_LoG_ON
        cout<<"error 688"<<endl;
#endif
        MatrixXf qrsFsic=qrsFic.cast<float>()/float(fs);
        MatrixXf RRfsic=diff(qrsFsic);


        qrsFs[ic].data=qrsFsic;
        RRfs[ic].data=RRfsic;


    }
    MatrixXf cfact=MatrixXf ::Zero(ns,1);
    MatrixXf meRR=MatrixXf ::Zero(ns,1);
    MatrixXf madRR=MatrixXf ::Zero(ns,1);
    MatrixXf maddRR=MatrixXf ::Zero(ns,1);
    MatrixXf cFMsim=MatrixXf ::Zero(ns,1);
    MatrixXf chanIqf=MatrixXf ::Zero(ns,1);
#ifdef FecgQRSfDet_LoG_ON
    cout<<"error 703"<<endl;
#endif
    for(int ic=0;ic<ns;ic++){
        //ĳͨ   ź      ܲ5s     ҵ ̥      С  3        ͨ    
        if(RRfs[ic].data.rows()<3){
            chanIqf(ic,0)=100;
            continue;
        }
        else{
            meRR(ic,0)=median(RRfs[ic].data);
            /*if(meRR(ic,0)<0.35)
                cfact(ic,0)=0.3*(0.35-meRR(ic,0));
            else if(meRR(ic,0)>0.5)
                cfact(ic,0)=0.05*(meRR(ic,0)-0.5);
            else
                cfact(ic,0)=0;*/
            if(meRR(ic,0) < 0.24f) { // 250bpm
                cfact(ic,0) = 0.4f * (0.24f - meRR(ic,0));
            } else if(meRR(ic,0) > 3.0f) { // 20bpm
                cfact(ic,0) = 0.1f * (meRR(ic,0) - 3.0f);
            } else {
                if(meRR(ic,0)<0.35f)
                    cfact(ic,0)=0.3f*(0.35f-meRR(ic,0));
                else if(meRR(ic,0)>0.5f)
                    cfact(ic,0)=0.05f*(meRR(ic,0)-0.5f);
                else
                    cfact(ic,0)=0;
            }
            MatrixXf dRRfs = diff(RRfs[ic].data);
            MatrixXf ddRRfs = diff(dRRfs);
            madRR(ic, 0) = meansc(dRRfs.array().abs(), 0, 5);
            maddRR(ic, 0) = meansc(ddRRfs.array().abs(), 0, 5);
            cmpRes cmpres;
            cmpres = QRSdet_ann_cmp(qrsFs[ic].data, qrsMs, 0.1);
            cFMsim(ic, 0) = 0.05 * cmpres.nTP / (0.05 * cmpres.nTP + cmpres.nFP + cmpres.nFN);
//chanIqf ԽС   ź     Խ  
            chanIqf(ic, 0) = madRR(ic, 0) + maddRR(ic, 0) + cfact(ic, 0) + cFMsim(ic, 0);
        }
    }
    MatrixXi index(chanIqf.rows(),1);
    for(int i=0;i<chanIqf.size();i++){
        index(i,0)=i;
    }
    quicksort(chanIqf,index,0,int(chanIqf.rows())-1,1);
    int ics=index(0);
    //indexm=chanIqf(ics,0);
    int best_channel = index(0);      // 最优通道索引
    indexm = best_channel;           // 明确存储索引
    MatrixXf qrsFes=qrsFs[ics].data;
    return qrsFes;
}

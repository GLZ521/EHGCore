//
// Created by lidon on 2023/12/14.
//

#include "FecgQRSfDetCfica.h"
#include "core/common/logger.h"

MatrixXf FecgQRSfDetCfica(const MatrixXf &x0,int fs,const MatrixXf &qrsM){
    LOGGER_DEBUG("start fdet");
    int ndt=x0.rows();
    int ns=x0.cols();
    MatrixXf qrsMs=qrsM.array()/fs;
    MatrixXf  x=MatrixXf::Zero(ndt,ns);
    for(int i=0;i<x0.cols();i++){
        x.col(i)=(x0.col(i).array()-x0.col(i).mean())/Std1(x0.col(i));
    }
    MatrixXf in = x;
    MatrixXf fin(in.rows()+fs,in.cols());
    fin.topRows(fs)=in.topRows(fs);
    fin.bottomRows(in.rows())=in;
    int np=fin.rows();
    int nout=int(ceil(float(fin.rows())/float(round(fs/50))));
    MatrixXf xd=MatrixXf ::Zero(nout,1);
    decimate(fin,round(fs/50),xd);
    MatrixXf lbx=Medfilt1(xd,10);
    MatrixXf lb=MatrixXf ::Zero(lbx.rows()*round(fs/50),1);
    interp(lbx,round(fs/50),lb);
    MatrixXf out = fin.array() - lb.topRows(np).array();
    MatrixXf X = out.bottomRows(in.rows());

    MatrixXf  ecg=X;




    ////-----------    raw derivative filter coefficients (7ms before and after, 9ms in the middle)
    int nu=int(ceil(float(0.005)*float(fs)));
    int nz=int(floor(float(0.003)*float (fs)/float(2)))*2+1;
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
    //不需用到延迟z，将其大小置0
    MatrixXf z(0,1);
    MatrixXf a(1,1);
    a<<1;
    for(int i=0;i<ns;i++){
        decgr_tmp.col(i)=filter1(b,a,ecgfx.col(i),z);
    }

    MatrixXf decgr=decgr_tmp.bottomRows(ndt);

    Matrix<float,3,1> b1;
    Matrix<float,3,1> a1;
    b1<<0.0542813843322932,0,-0.0542813843322932;
    a1<<1,-1.89012920666284,0.891437231335414;


//    MatrixXf  decgBp(decgr.rows(),decgr.cols());
//    for(int i=0;i<decgr.cols();i++){
//        decgBp.col(i)=filtfilt(b1,a1,decgr.col(i));
//    }
    MatrixXf adecg=decgr.array().abs();

    MatrixXf  adecgBp=MatrixXf::Zero(adecg.rows(),adecg.cols());
    for(int i=0;i<adecg.cols();i++){
        adecgBp.col(i)=filter1(b1,a1,adecg.col(i),z);
    }



//    FILE *ehg;
//
//    if((ehg=fopen("G:/algo_decgr","w"))==NULL){
//        LOGGER_DEBUG("can not open data file\n");
//        exit(0);
//    }
//    for (int i=0;i<decgr.rows();i++){
//        fLOGGER_DEBUG(ehg,"%f  %f  %f  %f  %f  %f  %f  %f  %f  %f  %f  %f\n",decgr(i,0),decgr(i,1),decgr(i,2),decgr(i,3),decgr(i,4),decgr(i,5),decgr(i,6),decgr(i,7),decgr(i,8),decgr(i,9),decgr(i,10),decgr(i,11));
//    }
//
//    fclose(ehg);



    MatrixXf RRms=(diff(qrsM))/float(fs);
    QRSFS qrsFs[ns];
    QRSFS RRfs[ns];
    LOGGER_DEBUG("error 523");
    for(int ic=0;ic<ns;ic++){

        MatrixXf decgic=decgr.col(ic);
        MatrixXf adecgBpic=adecgBp.col(ic);
        float pth=0.35;
//        if(adecgBpic.all()==0){
//            LOGGER_DEBUG("adecgbpic = 0");
//            exit('1');
//        }
//        LOGGER_DEBUG(decgic.topRows(200));
//        if(decgic.all()==0){
//            LOGGER_DEBUG("decgic = 0");
//            exit('1');
//        }
        MatrixXf qrsFp1=QRSdetectorF1(adecgBpic,decgic,fs,pth,0.45,0.8);
        if(qrsFp1.size()==0){
            qrsFs[ic].data.resize(0,0);
            RRfs[ic].data.resize(0,0);
            continue;
        }
//        LOGGER_DEBUG("qrsFp1 size"<<qrsFp1.rows()<<" "<<qrsFp1.cols());
        MatrixXf RRfs1=diff(qrsFp1)/float(fs);
//        LOGGER_DEBUG("err 536 "<<"RRfs1:: "<<RRfs1.rows()<<" "<<RRfs1.cols());
        MatrixXf RRfsc11=RRfs1;
        MatrixXi index=MatrixXi::Zero(RRfs1.rows(),RRfs1.cols());
        for(int i=0;i<index.rows();i++){
            index(i,0)=i;
        }
        quicksort(RRfsc11,index,0,int(RRfs1.rows())-1,1);
        MatrixXf RRfsc1=MatrixXf ::Zero(1,1);
        if(round(0.05*RRfsc11.size())<1)
            RRfsc1=RRfsc11.topRows(round(0.95*RRfsc11.size()));
        else
            RRfsc1=RRfsc11.middleRows(round(0.05*RRfsc11.size())-1,round(0.95*RRfsc11.size())-round(0.05*RRfsc11.size())+1);
        RRfsc11.resize(0,0);

        //hist函数matlab中如果主动未设置vp则大小为10
        MatrixXi nb=MatrixXi::Zero(10,1);
        MatrixXf vp=MatrixXf::Zero(10,1);
        nb=hist(RRfsc1,vp,0);
        int ibm=0;
        int minkkkkk=0;
//        找到RR间隔的众数即为RRst
        nb.maxCoeff(&ibm,&minkkkkk);
        float RRst=vp(ibm,0);
        LOGGER_DEBUG("error 553");
        MatrixXf adRR=diff(RRfs1).array().abs();
//        LOGGER_DEBUG("adRR::");
//        LOGGER_DEBUG(adRR);
        MatrixXf adRRx=MatrixXf::Zero(adRR.rows()+4,adRR.cols());
        adRRx.topRows(2)=adRR.row(0).replicate(2,1);
        adRRx.middleRows(2,adRR.rows())=adRR;
        adRRx.bottomRows(2)=adRR.row(adRR.rows()-1).replicate(2,1);
        Matrix<float,5,1> b2;
        Matrix<float,1,1> a2;
        b2<<1,1,1,1,1;
        a2<<1;
        MatrixXf mvadRR_tmp=filter1(b2,a2,adRRx,z);
//        LOGGER_DEBUG("mvadRR_filt::");
//        LOGGER_DEBUG(mvadRR_tmp);
        MatrixXf mvadRR=mvadRR_tmp.bottomRows(adRR.rows());
        mvadRR_tmp.resize(0,0);

        float thad=0.4;
        int RRoklen =0;
        VectorXi isRRok(0);
        VectorXi ieRRok(0);
        int im=0;
        int flag=0;
        LOGGER_DEBUG("error 577");
        while(RRoklen==0){
            //防止陷入死循环
            if(flag++>100){
                break;
            }
            for(int j=1;j<=4;j++){
                int jint=1;
                int RRokFlag=0;
                isRRok.resize(0);
                ieRRok.resize(0);
                for(int i=1;i<=mvadRR.rows();i++){
//                    如果以下条件不成立，直接跳过，直到成立时ieRRok增加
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
                    ieRRok(jint-1)=mvadRR.rows();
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
        LOGGER_DEBUG("error 629,thad: {}, im: {}, isrrok: {}, ierrok: {}",thad,im,isRRok(im)-1,ieRRok(im)-1);
        float RRsmi=RRfs1.middleRows(isRRok(im)-1,ieRRok(im)-isRRok(im)+1).mean();
        int iqis=qrsFp1(isRRok(im)-1,0);
        int iqie=qrsFp1(ieRRok(im)-1,0);
        LOGGER_DEBUG("iqis::{},iqie::{}",iqis,iqie);
        float sgnOklens=float(iqie-iqis)/float(fs);

////        %   --- Fetal QRS detection in backward direction starting from the end
////       %       of the identified "good" RR interval
        pth=0.2;
        MatrixXf tmp1=adecgBpic(seq(iqie,0,fix<-1>),0);
        MatrixXf tmp2=decgic(seq(iqie,0,fix<-1>),0);
        ////倒序切片不是block，直接作为函数参数报错，可设置临时变量
        LOGGER_DEBUG("error 641");
        MatrixXf qrsFb=QRSdetectorF2(tmp1,tmp2,fs,pth,RRst,RRsmi,sgnOklens,1);
        tmp1.resize(0,0);
        tmp2.resize(0,0);
        if(qrsFb.size()==0){
            qrsFs[ic].data.resize(0,0);
            RRfs[ic].data.resize(0,0);
            continue;
        }
        qrsFb=iqie-qrsFb(seq(qrsFb.rows()-1,0,fix<-1>),0).array();

////        %   --- Fetal QRS detection in forward direction starting from the beginning
////        %       of the identified "good"  RR interval
        pth=0.2;
        LOGGER_DEBUG("error 650");
        MatrixXf qrsFf=QRSdetectorF2(adecgBpic.bottomRows(adecgBpic.rows()-iqis+1),decgic.bottomRows(decgic.rows()-iqis+1),fs,pth,RRst,RRsmi,sgnOklens,0);/////
        if(qrsFf.size()==0){
            qrsFs[ic].data.resize(0,0);
            RRfs[ic].data.resize(0,0);
            continue;
        }
        LOGGER_DEBUG("error 652");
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
        LOGGER_DEBUG("error 688");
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
    LOGGER_DEBUG("error 703");
    for(int ic=0;ic<ns;ic++){
        //某通道信号质量很差，5s窗长找到胎心数量小于3，丢弃此通道，
        if(RRfs[ic].data.rows()<3){
            chanIqf(ic,0)=100;
            continue;
        }
        else{
            meRR(ic,0)=median(RRfs[ic].data);
            if(meRR(ic,0)<0.35)
                cfact(ic,0)=0.3*(0.35-meRR(ic,0));
            else if(meRR(ic,0)>0.5)
                cfact(ic,0)=0.05*(meRR(ic,0)-0.5);
            else
                cfact(ic,0)=0;
            MatrixXf dRRfs = diff(RRfs[ic].data);
            MatrixXf ddRRfs = diff(dRRfs);
            madRR(ic, 0) = meansc(dRRfs.array().abs(), 0, 5);
            maddRR(ic, 0) = meansc(ddRRfs.array().abs(), 0, 5);
            cmpRes cmpres;
            cmpres = QRSdet_ann_cmp(qrsFs[ic].data, qrsMs, 0.1);
            cFMsim(ic, 0) = 0.05 * cmpres.nTP / (0.05 * cmpres.nTP + cmpres.nFP + cmpres.nFN);
//chanIqf 越小，信号质量越好
            chanIqf(ic, 0) = madRR(ic, 0) + maddRR(ic, 0) + cfact(ic, 0) + cFMsim(ic, 0);
        }
    }
    MatrixXi index(chanIqf.rows(),1);
    for(int i=0;i<chanIqf.size();i++){
        index(i,0)=i;
    }
    quicksort(chanIqf,index,0,int(chanIqf.rows())-1,1);
    int ics=index(0);
    MatrixXf qrsFes=qrsFs[ics].data;
    return qrsFes;
}
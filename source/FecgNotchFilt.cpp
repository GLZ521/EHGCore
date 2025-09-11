//
// Created by lidon on 2023/11/2.
//
#include "constant.h"
#include "FecgNotchFilt.h"
#include "core/common/logger.h"

#define Pi 3.141592653589793
void notchCoeff(float fn,float roc,Ref<MatrixXf> a,Ref<MatrixXf> b){
    float ro=1.0;
    float phi=2.0*Pi*fn;
    float c=cos(phi);
    float d=sin(phi);
    b(0,0)=1.0;
    b(1,0)=-2.0*c*ro;
    b(2,0)=ro*ro;
    a(0,0)=1.0;
    a(1,0)=-2.0*c*roc;
    a(2,0)=roc*roc;
}


MatrixXf filtNotchFB(const MatrixXf &x,float fn,float bwn){
    float ro=1-bwn*2.166;
    MatrixXf a=MatrixXf ::Zero(3,1);
    MatrixXf b=a;
    notchCoeff(fn,ro,a,b);
//    MatrixXf xf;
    MatrixXf xf=filtfilt(b,a,x);
    return xf;
}

MatrixXf findi(const MatrixXf &bot,const MatrixXf &top,const MatrixXf &x){
    MatrixXf y(0,0);
    if(bot.size()==1 && top.size()==1){
        for(int i=0,j=0;i<x.rows();i++){
            if(x(i,0)>bot(0,0) && x(i,0)<top(0,0)){
                y.conservativeResize(j+1,1);
                y(j++,0)=i;
            }
        }
    }else if(bot.size()==2 && top.size()==2){
        for(int i=0,j=0;i<x.rows();i++){
            if((x(i,0)>bot(0,0) && x(i,0)<top(0,0)) || ((x(i,0)>bot(1,0) && x(i,0)<top(1,0)))){
                y.conservativeResize(j+1,1);
                y(j++,0)=i;
            }
        }
    }
    return y;
}

/** 函数说明: XXX: 这里能不能按照单点或多个点的方式处理
* @param x   60000*4的矩阵，输入已低通滤波后的信号(每列一个通道信号)。
* @param fs  采样率，采样率为1000。
* @return  60000*4的矩阵,输出陷波滤波后的信号矩阵(每列一个通道信号)。
*/
MatrixXf FecgNotchFilt(const MatrixXf &x,int fs,float &larger){
//    if (x.rows()!=WINDOW_SIZE || x.cols()!= CHANNELS){
//        LOGGER_DEBUG("FecgNotchFilt error :input data size is wrong!");
//        LOGGER_DEBUG("input data size is:("<<x.rows()<<","<<x.cols()<<")");
//        LOGGER_DEBUG("(WINDOW_SIZE,CHANNELS) is:("<<WINDOW_SIZE<<","<<CHANNELS<<")");
//        return x;
//    }
    if(!x.any()){
        LOGGER_DEBUG("FecgNotchFilt error :input data is all 0!");
        return x;
    }
    if(fs!=FS){
        LOGGER_DEBUG("FecgNotchFilt error :input fs is not FS!");
        LOGGER_DEBUG("input fs is:{}",fs);
        LOGGER_DEBUG("FS is:{}",FS);
        return x;
    }
    int ndt=x.rows();
    int ns=x.cols();
    MatrixXf Xf =MatrixXf ::Zero(ndt,ns);
    int Nx=x.rows();
    int a=floor(Nx/4.5);
    int b=a/2;
    int d=ceil(log2(a));
    int e=pow(2,d);
    int c=std::max(256,e);
    MatrixXf Px = MatrixXf::Zero(c/2+1,1);
    MatrixXf Fv = MatrixXf::Zero(c/2+1,1);

    for(int i=0;i<ns;i++){
        Px = MatrixXf::Zero(c/2+1,1);
        Fv = MatrixXf::Zero(c/2+1,1);
        Eigen::IOFormat fmt(Eigen::StreamPrecision, Eigen::DontAlignCols, ", ", "\n", "[", "]");
        std::stringstream ss,m,n;
        if (i==6) {
            if (x.rows()<=10) {
                ss << x.col(i).format(fmt);
            }
            else {
                ss << x.col(i).topRows(5).format(fmt);
            }
        // LOGGER_DEBUG("x.col({}): \n{}", i,ss.str());
        }
        pwelch(x.col(i),fs,Px,Fv);
                ///Px,Fv都是矩阵
        m << Px.topRows(15).format(fmt); 
        n << Fv.topRows(15).format(fmt); 
        // LOGGER_DEBUG("fs is {} ,Px is {} ,Fv is {} , ns is {}",fs,m.str(),n.str(),ns);
        // LOGGER_DEBUG("Px.shape is {} * {}",Px.rows(),Px.cols());
        // LOGGER_DEBUG("Fv.shape is {} * {}",Fv.rows(),Fv.cols());
        MatrixXf bot(1,1);
        MatrixXf top(1,1);
        bot<<49;
        top<<51;
        MatrixXf iF50w=findi(bot,top,Fv);
        MatrixXf F50w=Fv(iF50w.col(0),0);
        int imaxP50,op;
        float maxP50;
        maxP50=Px(iF50w.col(0),0).maxCoeff(&imaxP50,&op);
        float f50mP=F50w(imaxP50);
        bot.resize(2,1);
        top.resize(2,1);
        bot<<46,51;
        top<<49,54;
        MatrixXf iFes50w=findi(bot,top,Fv);
        float pem50w=Px(iFes50w.col(0),0).mean();
        float pestd50w=Std1(Px(iFes50w.col(0),0));
        float d50P=maxP50-pem50w;
        bool e50=d50P>5*pestd50w;



        bot.resize(1,1);
        top.resize(1,1);
        bot<<59;
        top<<61;
        MatrixXf iF60w=findi(bot,top,Fv);
        MatrixXf F60w=Fv(iF60w.col(0),0);
        int imaxP60;
        float maxP60;
        maxP60=Px(iF60w.col(0),0).maxCoeff(&imaxP60,&op);
        float f60mP=F60w(imaxP60);
        bot.resize(2,1);
        top.resize(2,1);
        bot<<56,61;
        top<<59,64;
        MatrixXf iFes60w=findi(bot,top,Fv);
        float pem60w=Px(iFes60w.col(0),0).mean();
        float pestd60w=Std1(Px(iFes60w.col(0),0));
        float d60P=maxP60-pem60w;
        bool e60=d60P>5*pestd60w;

        float fnotch;
        if(e50 || e60) {
            if (d50P > d60P)
                fnotch = f50mP;
            else
                fnotch = f60mP;
            float fnotchn = fnotch / float(fs);
            float bwn = float(1) / float(fs);

            Xf.col(i) = filtNotchFB(x.col(i), fnotchn, bwn);
            Xf.col(i) = filtNotchFB(Xf.col(i), float(2)*fnotchn, bwn);
            Xf.col(i) = filtNotchFB(Xf.col(i), float(3)*fnotchn, bwn);
            Xf.col(i) = filtNotchFB(Xf.col(i), float(4)*fnotchn, bwn);
        }else{
            Xf.col(i)=x.col(i);
        }
    }
    /*if(larger){
        Xf = Xf * larger;
    }
    else{
        float larger_new = 1;
        while(Xf.maxCoeff()<=50 || Xf.maxCoeff()>=200){
            if(Xf.maxCoeff()<=50){
                Xf = Xf*2;
                larger_new = larger_new*2;
            }
            else if(Xf.maxCoeff()>=200){
                Xf = Xf/2;
                larger_new = larger_new/2;
            }
        }
        larger = larger_new;
    }*/
    return Xf;
}

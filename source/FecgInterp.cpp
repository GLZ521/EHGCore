#include "constant.h"
#include "FecgInterp.h"
#include "core/common/logger.h"

//MatrixXf fftw2matrix(fftw_complex *data,int len){
//    MatrixXf a(len,1);
//    for(int i=0;i<len;i++){
//        a(i,0)=data[i][0];
//    }
//}

fftw_complex *matrix2fftw1(MatrixXf a){
    fftw_complex *temp = (fftw_complex *)malloc(a.size() * sizeof(fftw_complex));
    for(int i=0;i<a.size();i++){
        temp[i][0]=a(i,0);
        temp[i][1]=0.0;
    }
    return temp;
}

/** 函数说明:
* @param x   60000*4的矩阵，输入已经过ICA独立成分分析后的分离源信号(每列一个通道信号)。
* @param fs  采样率，经过信号插值后，内插信号的采样率从1000变为2000。
* @param inter 信号扩展倍数，此处为2。
* @return  120000*4的矩阵,输出插值后的内插信号矩阵(每列一个通道信号)。
*/
MatrixXf FecgInterp(MatrixXf x,int &fs, int inter1 ){
//    if (x.rows()!=WINDOW_SIZE || x.cols()!= CHANNELS){
//        LOGGER_DEBUG("FecgInterp error :input data size is wrong!");
//        LOGGER_DEBUG("input data size is:("<<x.rows()<<","<<x.cols()<<")");
//        LOGGER_DEBUG("(WINDOW_SIZE,CHANNELS) is:("<<WINDOW_SIZE<<","<<CHANNELS<<")");
//        return x;
//    }
    if(!x.any()){
        LOGGER_DEBUG("FecgInterp error :input data is all 0!");
        return x;
    }
    if(fs!=FS){
        LOGGER_DEBUG("FecgInterp error :input fs is not FS!");
        LOGGER_DEBUG("input fs is{}",fs);
        LOGGER_DEBUG("FS is{}",FS);
        return x;
    }
    if(inter1!=INTER){
        LOGGER_DEBUG("FecgInterp error :input inter is not inter!");
        LOGGER_DEBUG("input inter is:{}",inter1);
        LOGGER_DEBUG("inter is:{}",INTER);
        return x;
    }
    MatrixXf Xi(inter1*x.rows(),x.cols());
    for(int j=0;j<x.cols();j++){
        fftw_complex *temp=matrix2fftw1(x.col(j));
        Xi.col(j)=interpft(temp,x.rows(),int(round(inter1*x.rows())));
    }
    fs=inter1*fs;
    return Xi;
}

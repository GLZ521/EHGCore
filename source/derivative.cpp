#include "derivative.h"
#include "constant.h"
MatrixXf derivative(const MatrixXf &ecg,int fs){
//    if (ecg.rows()!=WINDOW_SIZE|| ecg.cols()!= CHANNELS){
//        cout<<"derivative error :input data size is wrong!"<<endl;
//        cout<<"input data size is:("<<ecg.rows()<<","<<ecg.cols()<<")"<<endl;
//        cout<<"(WINDOW_SIZE*inter,CHANNELS) is:("<<WINDOW_SIZE*INTER<<","<<CHANNELS<<")"<<endl;
//        return ecg;
//    }
    if(!ecg.any()){
        cout<<"derivative error :input data is all 0!"<<endl;
        return ecg;
    }
    int nu=ceil(float(0.005)*float(fs));
    int nz=int(floor(float(0.003)*float(fs)/float(2)))*2+1;
    MatrixXf b=MatrixXf ::Zero(2*nu+nz,1);
    b.topRows(nu).setOnes();
    b.bottomRows(nu).array()=-1;

    MatrixXf a(1,1);
    a<<1;
    MatrixXf decgr(ecg.rows(),ecg.cols());
    for(int i=0;i<ecg.cols();i++){
        decgr.col(i)=filtfilt(b,a,ecg.col(i));
    }
    return decgr;
}


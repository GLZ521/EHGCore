#include "derivative.h"

MatrixXf derivative(const MatrixXf &ecg){
    int fs=200;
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


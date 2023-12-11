//
// Created by lidon on 2023/11/21.
//

#include "offline.h"


/**
 * 主要参数
 * @param fs 采样频率
 * @param R 延迟因子
 * @param ECG 原始数据
 * @return Qm,wm,Qf,wf 离线参数
 * @update 2023/11/22
*/

void offline(int fs,int R,const MatrixXf &ECG,MatrixXf &Qm,MatrixXf &wm,MatrixXf &Qf,MatrixXf &wf){
    if(!ECG.any()){
        cout<<"ECG error :all 0"<<endl;
        exit('0');
    }

    int indexm;
    MatrixXf Sem_all;
    double start=clock();
    MatrixXf X    =   FecgImpArtCanc(ECG,fs);
    MatrixXf Xd   =   FecgDetrFilt(X,fs);
    X.resize(0,0);
    MatrixXf Xf   =   FecgNotchFilt(Xd,fs);
    Xd.resize(0,0);
    MatrixXf Se   =   FecgICAm(Xf,fs,Qm,wm);////Qm,wm为母亲的白化矩阵和解混向量，需保存下来，在线直接用
    Xf.resize(0,0);
    MatrixXf xo   =   FecgInterp(Se,fs,inter);
    Se.resize(0,0);
    MatrixXi qrsM =   FecgQRSmDet(xo,fs,indexm);
    MatrixXf Xr   =   FecgQRSmCanc(xo,qrsM,fs,Sem_all);
    Sem_all.resize(0,0);
    xo.resize(0,0);
    qrsM.resize(0,0);
    MatrixXf Xr2  =   derivative(Xr);
    Xr.resize(0,0);
    MatrixXf Z    =   yanchibaihua3(Xr2.transpose(),R,po,Qf);////Qf为胎儿的白化矩阵
    Xr2.resize(0,0);
    MatrixXf Zt   =   Z.transpose();
    Z.resize(0,0);
    FecgICAm(Zt,fs,Qf,wf);////wf为胎儿的解混向量
    Zt.resize(0,0);
    double finish   = clock();
    double duration = (double)(finish - start) / CLOCKS_PER_SEC;
    printf("all time is %f seconds\n", duration);
}
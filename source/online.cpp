//
// Created by lidon on 2023/11/21.
//
#include "online.h"


//int fs = 1000;
//int inter=2;
//int R = 1;
//float po = 0;
//int sample_number = 5000 ;
//int channel_number = 4 ;

/**
 * 主要参数
 * @param fs 采样频率
 * @param R 延迟因子
 * @param ECG 原始数据
 * @param Qm,wm,Qf,wf 离线参数
 * @return Semf 质量最好的滤波后的单通道原始信号，含母心和胎心
 * @return Sef 质量最好的单通道胎儿心电
 * @return Sem 质量最好的单通道母亲心电
 * @return qrsM 母亲心电位置
 * @return qrsf 胎儿心电位置
 * @update 2023/11/22
*/


void online(int &fs,int R,const MatrixXf &ECG,const MatrixXf &Qm,const MatrixXf &wm,const MatrixXf &Qf,const MatrixXf &wf,MatrixXf &Semf,MatrixXf &Sem,MatrixXf &Sef,MatrixXi &qrsM,MatrixXi &qrsf){
    int indexm;
    MatrixXf Sem_all;
    MatrixXf Sef_all;
    double start = clock();
    //去尖峰噪声
    if(!ECG.any()){
        cout<<"input all zero!"<<endl;
        exit('0');
    }
    MatrixXf X    =   FecgImpArtCanc(ECG,fs);
    //低通滤波
    MatrixXf Xd   =   FecgDetrFilt(X,fs);
    X.resize(0,0);
    //陷波，输出的原始数据即为陷波后的数据
    MatrixXf Xf   =   FecgNotchFilt(Xd,fs);
    Xd.resize(0,0);
    //通过白化矩阵和解混向量得到源信号
    MatrixXf Se   =   wm*Qm*Xf.transpose();
    Se=Se.transpose().eval();
    //扩展信号，主要是扩充数据，可以不需？？看测试结果，在matlab进行本地测试时是可以不用，
    // 若不需要此函数,将函数注释，将以下的xo替换成Se
    MatrixXf xo   =   FecgInterp(Se,fs,inter);
    Se.resize(0,0);
    //检测母亲心电，输出通道最好的序列
    qrsM =   FecgQRSmDet(xo,fs,indexm);
    //输出滤波后的通道质量最好的原始信号
    Semf=Xf.col(indexm);
    //剥离母亲心电信号，同时输出剥离后的和母亲心电
    MatrixXf Xr   =   FecgQRSmCanc(xo,qrsM,fs,Sem_all);
    //输出质量最好的母亲心电
    Sem=Sem_all.col(indexm);
    xo.resize(0,0);
    //差分滤波
    MatrixXf Xr2  =   derivative(Xr);
    //延迟白化,延迟需不需要，看测试
    MatrixXf Z    =   yanchibaihua(Xr2.transpose(),R,Qf);
    Xr2.resize(0,0);
    //通过解混向量得到源信号
    MatrixXf Ser  =   (wf*Qf*Z).transpose();
    Z.resize(0,0);
    //检测胎儿心电
    MatrixXf qrsFcfica = FecgQRSfDet(Ser,fs,qrsM.cast<float>());
    qrsf=(qrsFcfica*float(fs)).cast<int>();
    //胎儿所有通道心电
    FecgQRSmCanc(Xr,qrsf,fs,Sef_all);
    Xr.resize(0,0);
    //输出胎儿心电信号质量最好的通道
    //求各通道rms值，选择最大的即为最好的
    MatrixXf Ser_tmp=(Sef_all.array().square()).colwise().sum().array().pow(0.5)/pow(Sef_all.rows(),2);
    int indexf,indexColf;
    Ser_tmp.maxCoeff(&indexf,&indexColf);
//    indexf = Ser_tmp.maxCoeff() ;
//    std::ptrdiff_t  i ,j;
//    Ser_tmp.maxCoeff(&i,&j) ;
//    MatrixXf::Index   maxIndex;
//    Ser_tmp.maxCoeff(&maxIndex);
    Sef=Sef_all.col(indexf);
//    cout<<"qrsM"<<qrsM<<endl;
//    cout<<"qrsFcfica"<<qrsFcfica<<endl;
    double finish   = clock();
    double duration = (double)(finish - start) / CLOCKS_PER_SEC;
    printf("all time is %f seconds\n", duration);
}

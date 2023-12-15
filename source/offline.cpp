//
// Created by lidon on 2023/11/21.
//

#include "offline.h"

///文件输出函数
void file_output(char* loadpath,const MatrixXf array) {
    char* filepath = (char*)malloc(strlen(loadpath) + 1);
    if (filepath == NULL) {
        printf("Memory allocation error.");
        exit(1);
    }

    sprintf(filepath, "%s", loadpath);
    FILE *fpWrite = fopen(filepath, "w");
    if (fpWrite == NULL) {
        printf("File can not open.");
        fflush(stdout);
        exit(1);
    }

    for (int i = 0; i < array.rows(); i++){
        for (int j = 0; j < array.cols(); ++j) {
            if(j!=array.cols()-1)
                fprintf(fpWrite, "%f  ", array(i,j));
            else
                fprintf(fpWrite, "%f\n", array(i,j));
        }
    }
    printf("成功写入。\n");
    fclose(fpWrite);
    free(filepath);
    fpWrite = NULL;
}
/**
 * 主要参数
 * @param fs 采样频率
 * @param R 延迟因子
 * @param ECG 原始数据
 * @return Qm,wm,Qf,wf 离线参数
 * @update 2023/11/22
*/

void offline(int fs,int R,const MatrixXf &ECG,MatrixXf &Qm,MatrixXf &wm,MatrixXf &Qf,MatrixXf &wf){
    if (ECG.rows()!=WINDOW_SIZE || ECG.cols()!= CHANNELS){
        cout<<"offline error :input data size is wrong!"<<endl;
        cout<<"input data size is:("<<ECG.rows()<<","<<ECG.cols()<<")"<<endl;
        cout<<"(WINDOW_SIZE,CHANNELS) is:("<<WINDOW_SIZE<<","<<CHANNELS<<")"<<endl;
    }
    if(!ECG.any()){
        cout<<"offline error :input data is all 0!"<<endl;
    }
    if(fs!=FS){
        cout<<"offline error :input fs is not FS!"<<endl;
        cout<<"input fs is"<<fs<<endl;
        cout<<"FS is"<<FS<<endl;
    }
    if(R!=R_delay){
        cout<<"offline error :input R is not R_delay!"<<endl;
        cout<<"input R is"<<R<<endl;
        cout<<"R_delay is"<<R_delay<<endl;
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
//    cout<<"qrsM:"<<qrsM<<endl;
    Sem_all.resize(0,0);
    xo.resize(0,0);
    qrsM.resize(0,0);
    MatrixXf Xr2  =   derivative(Xr,fs);
    Xr.resize(0,0);
    MatrixXf Z    =   yanchibaihua3(Xr2.transpose(),R,po,Qf);////Qf为胎儿的白化矩阵
    Xr2.resize(0,0);
    MatrixXf Zt   =   Z.transpose();
    Z.resize(0,0);
    FecgICAf(Zt,fs,wf);////wf为胎儿的解混向量
    Zt.resize(0,0);
    double finish   = clock();
    double duration = (double)(finish - start) / CLOCKS_PER_SEC;
    printf("all time is %f seconds\n", duration);
}
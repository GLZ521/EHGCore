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
//    cout<<"成功写入。\n"<<endl;
    fclose(fpWrite);
    free(filepath);
    fpWrite = NULL;
}

///文件输入函数
void file_input(char* loadpath,MatrixXf &array,int data_length) {
    FILE *ehg;
    MatrixXf ECG(data_length,CHANNELS);
//    char* filepath = (char*)malloc(strlen(loadpath) + 1);
    if (loadpath == NULL) {
        printf("Memory allocation error.");
        exit(1);
    }
//    cout<<"loadpath:"<<loadpath<<endl;
//    cout<<"filepath:"<<filepath<<endl;
    if((ehg=fopen(loadpath,"r"))==NULL){
        printf("can not open data file\n");
        exit(0);
    }
    for (int i=0;i<data_length;i++){
        for (int j = 0; j < CHANNELS; ++j) {
            if(j!=CHANNELS-1)
                fscanf(ehg, "%f  ",&ECG(i,j));
            else
                fscanf(ehg, "%f\n",&ECG(i,j));
        }
    }
    fclose(ehg);
    array = ECG;
}

/**
 * 主要参数
 * @param fs 采样频率
 * @param R 延迟因子
 * @param ECG 原始数据
 * @return Qm,wm,Qf,wf 离线参数
 * @update 2023/11/22
*/

void offline(int fs,int R,const MatrixXf &ECG,MatrixXf &Qm,MatrixXf &wm,MatrixXf &Qf,MatrixXf &wf,int offline_err){
#ifdef OFFLINE_LOG_ON
    cout<<"offline begin"<<endl;
#endif
    if (ECG.rows()!=WINDOW_SIZE || ECG.cols()!= CHANNELS){
        cout<<"offline error :input data size is wrong!"<<endl;
        cout<<"input data size is:("<<ECG.rows()<<","<<ECG.cols()<<")"<<endl;
        cout<<"(WINDOW_SIZE,CHANNELS) is:("<<WINDOW_SIZE<<","<<CHANNELS<<")"<<endl;
        offline_err = 1;
    }
    if(!ECG.any()){
        cout<<"offline error :input data is all 0!"<<endl;
        offline_err = 1;
    }
    if(fs!=FS){
        cout<<"offline error :input fs is not FS!"<<endl;
        cout<<"input fs is"<<fs<<endl;
        cout<<"FS is"<<FS<<endl;
        offline_err = 1;
    }
    if(R!=R_DELAY){
        cout<<"offline error :input R is not R_DELAY!"<<endl;
        cout<<"input R is"<<R<<endl;
        cout<<"R_DELAY is"<<R_DELAY<<endl;
        offline_err = 1;
    }
    int indexm;
    MatrixXf Sem_all;
    double start=clock();
    MatrixXf X    =   FecgImpArtCanc(ECG,fs);
#ifdef OFFLINE_LOG_ON
    cout<<"FecgImpArtCanc is right"<<endl;
#endif
    MatrixXf Xd   =   FecgDetrFilt(X,fs);
#ifdef OFFLINE_LOG_ON
    cout<<"FecgDetrFilt is right"<<endl;
#endif
    X.resize(0,0);
    MatrixXf Xf   =   FecgNotchFilt(Xd,fs);
#ifdef OFFLINE_LOG_ON
    cout<<"FecgNotchFilt is right"<<endl;
#endif
    Xd.resize(0,0);
    MatrixXf Se   =   FecgICAm(Xf,fs,Qm,wm);////Qm,wm为母亲的白化矩阵和解混向量，需保存下来，在线直接用
#ifdef OFFLINE_LOG_ON
    cout<<"FecgICAm is right"<<endl;
#endif
    Xf.resize(0,0);
    MatrixXf xo   =   FecgInterp(Se,fs,INTER);
#ifdef OFFLINE_LOG_ON
    cout<<"FecgInterp is right"<<endl;
#endif
    Se.resize(0,0);
    MatrixXi qrsM =   FecgQRSmDet(xo,fs,indexm);
#ifdef OFFLINE_LOG_ON
    cout<<"FecgQRSmDet is right"<<endl;
#endif
    MatrixXf Xr   =   FecgQRSmCanc(xo,qrsM,fs,Sem_all);
#ifdef OFFLINE_LOG_ON
    cout<<"FecgQRSmCanc is right"<<endl;
#endif
//    cout<<"qrsM:"<<qrsM<<endl;
    Sem_all.resize(0,0);
    xo.resize(0,0);
    qrsM.resize(0,0);
    MatrixXf Xr2  =   derivative(Xr,fs);
#ifdef OFFLINE_LOG_ON
    cout<<"derivative is right"<<endl;
#endif
    Xr.resize(0,0);
    MatrixXf Z    =   yanchibaihua3(Xr2.transpose(),R,PO,Qf);////Qf为胎儿的白化矩阵
#ifdef OFFLINE_LOG_ON
    cout<<"yanchibaihua3 is right"<<endl;
#endif
    Xr2.resize(0,0);
    MatrixXf Zt   =   Z.transpose();
    Z.resize(0,0);
    FecgICAf(Zt,fs,wf);////wf为胎儿的解混向量
#ifdef OFFLINE_LOG_ON
    cout<<"FecgICAf is right"<<endl;
#endif
    Zt.resize(0,0);
    double finish   = clock();
    double duration = (double)(finish - start) / CLOCKS_PER_SEC;
    printf("all time is %f seconds\n", duration);
}

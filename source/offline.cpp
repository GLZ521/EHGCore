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

void offline(int &fs,int R,const MatrixXf &ECG,MatrixXf &Qm,MatrixXf &wm,MatrixXf &Qf,MatrixXf &wf,int &offline_err,float &larger,double &offtime,int &num_m,int &num_f){
    ///初始化频率为FS，因后续fs会改变，因此这里需要重新初始化
    fs = FS;
    ///初始化数据放大倍数larger
    larger = 0;
#ifdef OFFLINE_LOG_ON
    cout<<"offline begin"<<endl;
#endif
//    if (ECG.rows()!=OFF_WINDOW_SIZE_K || ECG.cols()!= CHANNELS){
//        cout<<"offline error :input data size is wrong!"<<endl;
//        cout<<"input data size is:("<<ECG.rows()<<","<<ECG.cols()<<")"<<endl;
//        cout<<"(WINDOW_SIZE,CHANNELS) is:("<<WINDOW_SIZE<<","<<CHANNELS<<")"<<endl;
//        offline_err = 1;
//    }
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
    ///质量最好通道索引
    int indexm;
    ///母亲全通道心电数据
    MatrixXf Sem_all;
    MatrixXi qrsM;
    double start=clock();
    // XXX: 已经实现大部分，但是待验证。缺少实现KV的部分？
    // 160～180ms
    // 50～60ms 并且分散处理 分散5s。 0.04ms
    MatrixXf X    =   FecgImpArtCanc(ECG,fs,offline_err);
    double finish0=clock();
    double dura=(finish0 - start) / CLOCKS_PER_SEC;
    printf("impart time is %f seconds\n", dura);
#ifdef OFFLINE_LOG_ON
    cout<<"FecgImpArtCanc is right"<<endl;
#endif
    if(larger){
        X = X* larger;
    }else{
        float larger_new = 1;
        float X_max = X.maxCoeff();
        while(X_max<=50 || X_max>=200){
            if(X_max<=50){
                X_max = X_max*2;
                larger_new = larger_new*2;
            }else if(X_max>=200){
                X_max = X_max/2;
                larger_new = larger_new/2;
            }
        }
        larger = larger_new;
        X = X* larger;
    }
    /*去掉差分滤波*/
//    MatrixXf Xd  =   derivative(X,fs);
    MatrixXf Xr=X;
    for (int k=0;k<2;k++){
        MatrixXf X0=Xr;
        MatrixXf Q;
        MatrixXf X1    =   yanchibaihua3(X0.transpose(),R,PO,Q,offline_err);
        X1             =   X1.transpose().eval();
#ifdef OFFLINE_LOG_ON
        cout<<"yanchibaihua3 is right"<<endl;
#endif
        MatrixXf Se    =   FecgICAm(X1,fs,offline_err);
        #ifdef OFFLINE_LOG_ON
        cout<<"FecgICAm is right"<<endl;
        #endif
        MatrixXf yc;
        dis_spike(Se.transpose(),0.6,yc);
        #ifdef OFFLINE_LOG_ON
        cout<<"dis_spike is right"<<endl;
        #endif
        int peakinterval=int(float(0.3)*float(fs));
        int lenF=0;
        cell *F= new cell[yc.rows()];
        cell F1;
        MatrixXf coef_s(yc.rows(),1);
        MatrixXf coef_w(yc.rows(),1);
        int ind[yc.rows()];
        for(int i=0,j=0;i<yc.rows();i++){
            MatrixXf tmp=yc.row(i);
            F1=getspike(tmp,fs,peakinterval);
            if(F1.size==0){
                coef_w(i,0)=10;
                coef_s(i,0)=10;
                ind[i]=F1.index;
                F[i].data=MatrixXf ::Zero(0,0);
            }else{
                MatrixXf a=diff(F1.data.cast<float>());
                MatrixXf b=tmp(F1.data.col(0),0);
                coef_s(i,0)=Std1(a)/a.mean();
                coef_w(i,0)=Std1(b)/abs(b.mean());
                ind[i]=F1.index;
                F[i].data =F1.data;
            }
        }
        MatrixXf sw=coef_s.array()+0.3*coef_w.array();
        MatrixXi ind1(yc.rows(),1);
        for(int i=0;i<yc.rows();i++){
            ind1(i,0)=i;
        }
        quicksort(sw,ind1,0,yc.rows()-1,1);
        cell *F2=new cell[4];
        lenF = REFER_NUM;
        for(int j=0;j<lenF;j++){
            F2[j].data=F[ind1(j,0)].data;
        }
        delete []F;
#ifdef OFFLINE_LOG_ON
        cout<<"getspike is right"<<endl;
#endif
        float win=float(0.01)*float(fs);
        MatrixXf refer=MatrixXf ::Zero(0,0);
        if(lenF!=0){
            refer=MatrixXf ::Zero(lenF,Se.rows());
            for(int i=0;i<lenF;i++){
                if(F2[i].data.size()!=0){
                    for(int j=0;j<F2[i].data.size();j++){
                        refer(i,seq(max(F2[i].data(j,0)-win,1)-1,min(F2[i].data(j,0)+win,Se.rows())-1)).array()=1;
                    }
                }
            }
        }
#ifdef OFFLINE_LOG_ON
        cout<<"for refer is right"<<endl;
#endif
        ///TODO::select refer
        ///spikenum=refer.rowwise.sum();
        ///set matrix b ,ie:: 1,2,3,4,5  ,type ==1
        ///snum=hist(spikenum,b,1);
        ///snum.maxCoeff(&x,&y);
        ///so interval=b(x)
        ///choose refer by interval
        int i=0;
        MatrixXf yt(refer.rows(),X1.rows());
        MatrixXf wt(refer.rows(),X1.cols());
        while(i<refer.rows()){
            MatrixXf ref=refer.row(i);
            MatrixXf wtt,ytt;
            cfica(X1.transpose(),ref,fs,wtt,ytt);
            wt.row(i)=wtt;
            yt.row(i)=ytt;
            i++;
        }
        if(k<1){
            qrsM =   FecgQRSmDet(yt.transpose(),fs,indexm);
            Xr   =   FecgQRSmCanc(X0,qrsM,fs,Sem_all,offline_err);
//            cout<<"wt data size is:("<<wt.rows()<<","<<wt.cols()<<")"<<endl;
            wm   =   wt;
            Qm   =   Q;
            MatrixXf a=diff(Sem_all);
            for(int i=0;i<Sem_all.cols();i++) {
                coef_s(i, 0) = Std1(Sem_all.col(i)) / Sem_all.col(i).mean();
                ind1(i,0)=i;
            }
            quicksort(coef_s,ind1,0,Sem_all.cols()-1,1);
            num_m=ind1(0,0);
        }else{
            MatrixXf qrsFcfica = FecgQRSfDet(yt.transpose(),fs,qrsM.cast<float>(),indexm);
            MatrixXi qrsF      = (qrsFcfica*fs).cast<int>();
            Xr   =   FecgQRSfCanc(X0,qrsF,fs,Sem_all,offline_err);
//            cout<<"wt data size is:("<<wt.rows()<<","<<wt.cols()<<")"<<endl;
            wf   =   wt;
            Qf   =   Q;
            MatrixXf a=diff(Sem_all);
            for(int i=0;i<Sem_all.cols();i++) {
                coef_s(i, 0) = Std1(Sem_all.col(i)) / Sem_all.col(i).mean();
                ind1(i,0)=i;
            }

            quicksort(coef_s,ind1,0,Sem_all.cols()-1,1);
            num_f=ind1(0,0);
        }
    }

    // 低通滤波
//    MatrixXf Xd   =   FecgDetrFilt(X,fs);
//#ifdef OFFLINE_LOG_ON
////    cout<<"FecgDetrFilt is right"<<endl;
//#endif
//
//    MatrixXf Xf   =   FecgNotchFilt(Xd,fs,larger);
//#ifdef OFFLINE_LOG_ON
////    cout<<"FecgNotchFilt is right"<<endl;
//#endif
////    Xd.resize(0,0);
//    MatrixXf Se   =   FecgICAm(X,fs,Qm,wm);////Qm,wm为母亲的白化矩阵和解混向量，需保存下来，在线直接用
//#ifdef OFFLINE_LOG_ON
//    cout<<"FecgICAm is right"<<endl;
//#endif
//    X.resize(0,0);
////    MatrixXf xo   =   FecgInterp(Se,fs,INTER);
//#ifdef OFFLINE_LOG_ON
//    cout<<"FecgInterp is right"<<endl;
//#endif
//    Se.resize(0,0);
//    MatrixXi qrsM =   FecgQRSmDet(Se,fs,indexm);
//#ifdef OFFLINE_LOG_ON
//    cout<<"FecgQRSmDet is right"<<endl;
//#endif
//    MatrixXf Xr   =   FecgQRSmCanc(Se,qrsM,fs,Sem_all,offline_err);
//    if (offline_err){
//        cout<<"FecgQRSfCanc in offline is wrong"<<endl;
//        cout<<"use next-step data to try offline!"<<endl;
//        return;
//    }
//#ifdef OFFLINE_LOG_ON
//    cout<<"FecgQRSmCanc is right"<<endl;
//#endif
////    cout<<"qrsM:"<<qrsM<<endl;
//    Sem_all.resize(0,0);
//    Se.resize(0,0);
//    qrsM.resize(0,0);
//    MatrixXf Xr2  =   derivative(Xr,fs);
//#ifdef OFFLINE_LOG_ON
//    cout<<"derivative is right"<<endl;
//#endif
//    Xr.resize(0,0);
//    MatrixXf Z    =   yanchibaihua3(Xr2.transpose(),R,PO,Qf);////Qf为胎儿的白化矩阵
//#ifdef OFFLINE_LOG_ON
//    cout<<"yanchibaihua3 is right"<<endl;
//#endif
//    MatrixXf Zt   =   Z.transpose();
//    MatrixXf Ser1 = FecgICAf(Zt,fs);////wf为胎儿的解混向量
//#ifdef OFFLINE_LOG_ON
//    cout<<"FecgICAf(Zt,fs,wf) is right"<<endl;
//#endif
//    Zt.resize(0,0);
//    ///无用矩阵
//    MatrixXf Ser=FecgICAf(Xr2,fs);
//#ifdef OFFLINE_LOG_ON
//    cout<<"FecgICAf(Xr2,fs,w) is right"<<endl;
//#endif
//    Xr2.resize(0,0);
//    MatrixXf yc;
//    dis_spike(Ser1.transpose(),0.6,yc);
//#ifdef OFFLINE_LOG_ON
//    cout<<"dis_spike is right"<<endl;
//#endif
//    MatrixXf yc1(Ser.cols()+yc.rows(),Ser.rows());
//    yc1.topRows(Ser.cols())=Ser.transpose();
//    yc1.bottomRows(yc.rows())=yc;
//    int peakinterval=int(float(0.3)*float(fs));
//    int lenF=0;
//    int totalSize=0;
//    cell *F= nullptr;
//    cell F1;
//    for(int i=0,j=0;i<yc1.rows();i++){
//        MatrixXf tmp=yc1.row(i);
//        F1=getspike(tmp,fs,peakinterval);
//        while(F1.size!=0){
//            cell* temp = new cell[lenF + F1.size]; // 创建临时数组以扩展
//            for (int i = 0; i < lenF; ++i) {
//                temp[i] = F[i]; // 复制之前的数据
//            }
//            for (int l = 0; l < F1.size; ++l) {
//                temp[lenF + l].data = F1.data.middleRows(F1.index(l, 0), F1.index(l + 1, 0) - F1.index(l, 0));
//            }
//
//            delete[] F; // 释放之前的内存
//            F = temp; // 更新指针
//            lenF += F1.size;
//            totalSize += 1;
//            F1.size -= 1;
//        }
//    }
//#ifdef OFFLINE_LOG_ON
//    cout<<"getspike is right"<<endl;
//#endif
//    float win=float(0.01)*float(fs);
//    MatrixXf refer=MatrixXf ::Zero(0,0);
//    if(lenF!=0){
//        refer=MatrixXf ::Zero(lenF,Ser.rows());
//        for(int i=0;i<lenF;i++){
//            if(F[i].data.size()!=0){
//                for(int j=0;j<F[i].data.size();j++){
//                    refer(i,seq(max(F[i].data(j,0)-win,1)-1,min(F[i].data(j,0)+win,Ser.rows())-1)).array()=1;
//                }
//            }
//        }
//    }
//#ifdef OFFLINE_LOG_ON
//    cout<<"for refer is right"<<endl;
//#endif
//    int i=0;
//    MatrixXf wt(refer.rows(),Z.rows());
//    while(i<refer.rows()){
//        MatrixXf ref=refer.row(i);
//        MatrixXf wtt;
//        cfica(Z,ref,fs,wtt);
//        wt.row(i)=wtt;
//        i++;
//    }
//#ifdef OFFLINE_LOG_ON
//    cout<<"cfica is right"<<endl;
//#endif
//    wf=wt;
    double finish   = clock();
    double duration = (double)(finish - start) / CLOCKS_PER_SEC;
    offtime += duration;
    printf("offline time is %f seconds\n", duration);
}

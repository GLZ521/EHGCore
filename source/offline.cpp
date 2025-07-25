//
// Created by lidon on 2023/11/21.
//

#include "offline.h"
#include "FecgNotchFilt.h"

///文件输出函数
void processHeartRateSlowData(const MatrixXf& X1, 
                             int fs, 
                             int peakinterval, 
                             MatrixXf& validSignals) 
{
    // 检查是否有需要处理的数据
    if(X1.cols() < 2) {
        std::cerr << "错误：输入矩阵必须至少包含2列数据" << std::endl;
        return;
    }
    MatrixXf x = X1.col(0).transpose();
        cell F1 = getspike(x, fs, peakinterval);
        x = X1.col(1).transpose();
        cell F2 = getspike(x, fs, peakinterval);
        MatrixXf peakPositions = F1.data;
        VectorXf intervals(peakPositions.rows() - 1);
        for (int i = 0; i < intervals.size(); ++i) {
            intervals[i] = peakPositions(i+1, 0) - peakPositions(i, 0);
        }
        float avgIntervalSec = intervals.mean() / fs;
        float heartRate1 = 60.0f / avgIntervalSec;
        MatrixXf peakPositions1 = F2.data;
        VectorXf intervals1(peakPositions1.rows() - 1);
        for (int i = 0; i < intervals1.size(); ++i) {
            intervals1[i] = peakPositions1(i+1, 0) - peakPositions1(i, 0);
        }
        float avgIntervalSec1 = intervals1.mean() / fs;
        float heartRate2 = 60.0f / avgIntervalSec1;
    if(heartRate1 <= heartRate2){
        validSignals = X1.col(0);
    }else{
        validSignals = X1.col(1);
    }
}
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
    printf("Write Successfully.\n");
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


void file_input1(const char* loadpath,MatrixXf &array,int data_length,int channel) {
    FILE *ehg;
    MatrixXf ECG(data_length,channel);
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
        for (int j = 0; j < channel; ++j) {
            if(j!=channel-1)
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
void offline(int &fs,int R,const MatrixXf &ECG,MatrixXf &Qm,MatrixXf &wm,MatrixXf &Qf,MatrixXf &wf,int &offline_err,
             float &larger,double &offtime,int &num_m,int &num_f){
    ///初始化频率为FS，因后续fs会改变，因此这里需要重新初始化
    fs = FS;
    MatrixXf ar;
    ///初始化数据放大倍数larger
    larger = 0;
#ifdef OFFLINE_LOG_ON
    cout<<"-----------------offline begin-----------------"<<endl;
#endif
//    if (ECG.rows()!=OFF_WINDOW_SIZE_K || ECG.cols()!= CHANNELS){
//        cout<<"offline error :input data size is wrong!"<<endl;
//        cout<<"input data size is:("<<ECG.rows()<<","<<ECG.cols()<<")"<<endl;
//        cout<<"(WINDOW_SIZE,CHANNELS) is:("<<WINDOW_SIZE<<","<<CHANNELS<<")"<<endl;
//        offline_err = 1;
//    }
    if(!ECG.any() || (ECG.array().isNaN().any())){
        cout<<"offline error :input data is all 0 or nan!"<<endl;
        offline_err = 1;
        return ;
    }
    if(fs!=FS){
        cout<<"offline error :input fs is not FS!"<<endl;
        cout<<"input fs is"<<fs<<endl;
        cout<<"FS is"<<FS<<endl;
        offline_err = 1;
        return ;
    }
    if(R!=R_DELAY){
        cout<<"offline error :input R is not R_DELAY!"<<endl;
        cout<<"input R is"<<R<<endl;
        cout<<"R_DELAY is"<<R_DELAY<<endl;
        offline_err = 1;
        return ;
    }
    ///质量最好通道索引
    int indexm;
    ///母亲全通道心电数据
    MatrixXf Sem_all;
    MatrixXi qrsM,qrsF;
    double start=clock();
    // XXX: 已经实现大部分，但是待验证。缺少实现KV的部分？
    // 160～180ms
    // 50～60ms 并且分散处理 分散5s。 0.04ms
    MatrixXf X    =   FecgImpArtCanc(ECG,fs,offline_err);
    MatrixXf filtered_data = FecgDetrFilt(X, fs);
    X = FecgNotchFilt(filtered_data,fs,larger);
    
    if(offline_err){
        cout<<"FecgImpArtCanc error !!"<<endl;
        return;
    }
    double finish0=clock();
    double dura=(finish0 - start) / CLOCKS_PER_SEC;
//    printf("impart time is %f seconds\n", dura);
#ifdef OFFLINE_LOG_ON
    cout<<"FecgImpArtCanc is right"<<endl;
#endif
    /*if(larger){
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
    }*/
    /*去掉差分滤波*/
//    MatrixXf Xd  =   derivative(X,fs);
    MatrixXf Xr = X;
    for (int k=0;k<2;k++){
#ifdef OFFLINE_LOG_ON
        DEBUG("this is "<<k+1<<" for begin !!");
#endif
        MatrixXf X0=Xr;
        MatrixXf Q;
        MatrixXf X1    =   yanchibaihua3(X0.transpose(),R,PO,Q,offline_err);
        if(offline_err){
            cout<<"this is "<<k+1<<" yanchibaihua3 error !!"<<endl;
            return;
        }
        X1             =   X1.transpose().eval();
        MatrixXf Re=X1;
#ifdef OFFLINE_LOG_ON
        cout<<"this is "<<k+1<<" yanchibaihua3 is right"<<endl;
#endif
        MatrixXf Se    =   FecgICAm(X1,fs,offline_err);
        MatrixXf result(Se.rows(), Se.cols() + X1.cols());
        result.leftCols(Se.cols()) = Se;       
        result.rightCols(X1.cols()) = X1;      

        int peakinterval=int(float(0.3)*float(fs));
        MatrixXf validSignals; // 存储有效信号的容器

        if(k == 0){
        vector<cell> validPeaks; // 存储有效峰的容器

        for (int col = 0; col < result.cols(); ++col) {
            // 提取当前信号列
            MatrixXf currentSignal = result.col(col);
            currentSignal = currentSignal.transpose();
            // 调用getspike检测峰值
            cell peakInfo = getspike(currentSignal,fs, peakinterval); // 注意转置为行向量
    
            // 检查峰值是否有效
            if (peakInfo.size == 0) {
                cout << "列 " << col << ": 未检测到有效峰值" << endl;
                continue; // 跳过无效信号
            }
            // 计算平均心率（次/分钟）
            MatrixXf peakPositions = peakInfo.data;
            VectorXf intervals(peakPositions.rows() - 1);
    
            // 计算峰值间隔（采样点）
            for (int i = 0; i < intervals.size(); ++i) {
                intervals[i] = peakPositions(i+1, 0) - peakPositions(i, 0);
            }
    
            // 计算平均心率
            float avgIntervalSec = intervals.mean() / fs;
            float heartRate = 60.0f / avgIntervalSec;
    
            // 心率验证
            if (heartRate > MAX_HEART_RATE) {
                cout << "列 " << col << ": 心率过高(" << heartRate << "bpm)" << endl;
                continue; // 跳过高频信号
            }
            // 保存有效信号
            if (validSignals.cols() == 0) {
                validSignals = currentSignal;
            } else {
                validSignals=validSignals.transpose();
                int oldCols = validSignals.cols();
                validSignals.conservativeResize(validSignals.rows(), oldCols + 1);
                // 使用指针操作直接填充数据
                for(int i = 0; i < currentSignal.rows(); i++) {
                    validSignals(i, oldCols) = currentSignal(i); 
                }
            }
    
            // 保存峰值信息
            validPeaks.push_back(peakInfo);
        }
    }



        ////防止其他数据出错
        if(!Se.any() || (Se.array().isNaN().any()) || offline_err){
            cout<<"dis_spike error :input data is all 0 or nan! or offline_err = 1"<<endl;
            offline_err = 1;
            return ;
        }
#ifdef OFFLINE_LOG_ON
        cout<<"FecgICAm is right"<<endl;
#endif
        MatrixXf yc;
        MatrixXf Se_tmp=Se.transpose();
        if (k==0){
            if(validSignals.cols() == 0)
            {
                processHeartRateSlowData(X1, fs, peakinterval, validSignals);
                printf("X1\n\n\n");
            }
            Se_tmp=validSignals.transpose();
            std::cout << "validSignals" << "大小: " << validSignals.rows() << " 行 × " << validSignals.cols() << " 列" << std::endl;
        }
        //MatrixXf Se_tmp=X1.transpose();
#ifdef OFFLINE_LOG_ON
        cout<<"dis_spike begin"<<endl;
#endif
        if(Se_tmp.rows() <= 1){
            yc = Se_tmp;
        }else{
            dis_spike(Se_tmp,0.6,yc);
        }
        if (!yc.any()){
            offline_err++ ;
            return ;
        }
#ifdef OFFLINE_LOG_ON
        cout<<"dis_spike is right"<<endl;
#endif
        int lenF=0;
        cell *F= new cell[yc.rows()];
        cell F1;
        MatrixXf coef_s(yc.rows(),1);
        MatrixXf coef_w(yc.rows(),1);
        int ind[yc.rows()];
        int kf = 0;
        for(int i=0,j=0;i<yc.rows();i++){
            MatrixXf tmp=yc.row(i);
            ////防止其他数据出错
            if(!tmp.any() || (tmp.array().isNaN().any()) || offline_err){
                cout<<"dis_spike error :input data is all 0 or nan! or offline_err = 1"<<endl;
                F1.data=MatrixXf ::Zero(0,0);
                F1.size=0;
                F1.index=0;
            }
            else
                //TODO:FIXME
                F1=getspike(tmp,fs,peakinterval);
            if(F1.size==0){
                kf++;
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
#ifdef OFFLINE_LOG_ON
        cout<<"getspike for  is right"<<endl;
#endif
        if(kf==yc.rows()){
            offline_err=1;
            return;
        }
        MatrixXf sw=coef_s.array()+0.3*coef_w.array();
        MatrixXi ind1(yc.rows(),1);
        for(int i=0;i<yc.rows();i++){
            ind1(i,0)=i;
        }
        quicksort(sw,ind1,0,yc.rows()-1,1);
        lenF = min(REFER_NUM,yc.rows());
        cell *F2=new cell[lenF];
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
        cout<<"--------total "<<refer.rows()<<" cfica  ::-------"<<endl;
        while(i<refer.rows()){
            MatrixXf ref=refer.row(i);
            MatrixXf wtt,ytt;
//            cout<<"star "<<i+1<<" cfica"<<endl;
            cfica(X1.transpose(),ref,fs,wtt,ytt);
            wt.row(i)=wtt;
            yt.row(i)=ytt;
            i++;
        }
#ifdef OFFLINE_LOG_ON
        cout<<"cfica is right"<<endl;
#endif
        if(yt.array().isNaN().any()){
            offline_err=1;
            return;
        }
        coef_s.resize(X0.cols(),1);
        coef_w.resize(X0.cols(),1);
        ind1.resize(X0.cols(),1);
        if(k<1){
            qrsM =   FecgQRSmDet(yt.transpose(),fs,indexm);
//            DEBUG("qrsM  :   " << qrsM) ;
#ifdef OFFLINE_LOG_ON
            DEBUG("FecgQRSmDet is right");
#endif
            Xr   =   FecgQRSmCanc(X0,qrsM,fs,Sem_all,offline_err,ar);
#ifdef OFFLINE_LOG_ON
            DEBUG("FecgQRSmCanc is right");
#endif
//            cout<<"mCanc is right"<<endl;
//            cout<<"wt data size is:("<<wt.rows()<<","<<wt.cols()<<")"<<endl;
            if(offline_err){
                cout<<"FecgQRSmCanc error !!"<<endl;
                return;
            }
            wm   =   wt;
            Qm   =   Q;
//            MatrixXf a=diff(Sem_all);
#ifdef OFFLINE_LOG_ON
            DEBUG("diff is right");
            DEBUG("  Sem_all.cols()::  "<<Sem_all.cols());
            DEBUG("  coef_s.rows()::  "<<coef_s.rows());
            DEBUG("  ind1.rows()::  "<<ind1.rows());
#endif
            for(int i=0;i<Sem_all.cols();i++) {
#ifdef OFFLINE_LOG_ON
                DEBUG(" this is "<<i<<" for ");
#endif
                coef_s(i, 0) = Std1(Sem_all.col(i)) / abs(Sem_all.col(i).mean());
                ind1(i,0)=i;
            }
#ifdef OFFLINE_LOG_ON
            DEBUG(" for coef_s is right");
#endif
            quicksort(coef_s,ind1,0,Sem_all.cols()-1,1);
            num_m=ind1(0,0);
#ifdef OFFLINE_LOG_ON
            DEBUG("mother is right");
#endif
        }else{
            MatrixXf qrsFcfica = FecgQRSfDet(yt.transpose(),fs,qrsM.cast<float>(),indexm);
#ifdef OFFLINE_LOG_ON
            DEBUG("FecgQRSmDet is right");
#endif
            qrsF      = (qrsFcfica*fs).cast<int>();
            Xr   =   FecgQRSfCanc(X0,qrsF,fs,Sem_all,offline_err,ar);
#ifdef OFFLINE_LOG_ON
            DEBUG("FecgQRSmCanc is right");
#endif
            if(offline_err){
                cout<<"FecgQRSfCanc error !!"<<endl;
                return;
            }
//            cout<<"wt data size is:("<<wt.rows()<<","<<wt.cols()<<")"<<endl;
            wf   =   wt;
            Qf   =   Q;
            for(int i=0;i<Sem_all.cols();i++) {
                coef_s(i, 0) = Std1(Sem_all.col(i)) / abs(Sem_all.col(i).mean());
                ind1(i,0)=i;
            }
            quicksort(coef_s,ind1,0,Sem_all.cols()-1,1);
            num_f=ind1(0,0);
#ifdef OFFLINE_LOG_ON
            DEBUG("fetal is right");
#endif
        }
    }
    double finish   = clock();
    double duration = (double)(finish - start) / CLOCKS_PER_SEC;
    offtime += duration;
    DEBUG("offline success!") ;
    printf("offline time is %f seconds\n", duration);
}

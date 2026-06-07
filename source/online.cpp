//
// Created by lidon on 2023/11/21.
//
#include "online.h"
#include "offline.h"
#include "core/common/logger.h"
#include "core/config/EHGCoreConfig.h"
//int fs = 1000;
//int inter=2;
//int R = 1;
//float po = 0;
//int sample_number = 5000 ;
//int channel_number = 4 ;

/**
 * 主要参数
 * @param qrs QRS波位置
 * @param RR_gap QRS波的位置间隔
 * @param fs 采样频率
 * @param size 数组大小
 * @return RR数值，即心率数值变化
 */
MatrixXi RR_count(const MatrixXi &qrs,MatrixXi &Heart_gap,int fs,int size,int &HR){
#ifdef RR_COUNT_LOG_ON
    DEBUG("  RR_count begin!!  ");
#endif
    MatrixXi RR(size,1);
    Heart_gap = diff(qrs.cast<float>()).cast<int>();
    Heart_gap = abs(Heart_gap.array());
#ifdef RR_COUNT_LOG_ON
    DEBUG("  Heart_gap is :  "<<Heart_gap);
    DEBUG("  qrs is :  "<<qrs);
    DEBUG("  size is :  "<<size);
#endif
    MatrixXi RR_gap = (60.0*fs/Heart_gap.array().cast<float>()).cast<int>();
#ifdef RR_COUNT_LOG_ON
    DEBUG("  RR_gap is :  "<<RR_gap);
#endif
    ///心率计算 单位 次/分
    if(1==HR){
        HR = RR_gap.bottomRows(MOTHER_THRE-1).mean();
    }
    else{
        HR = RR_gap.bottomRows(FETAL_THRE-1).mean();
    }
#ifdef RR_COUNT_LOG_ON
    DEBUG("  HR is :  "<<HR);
#endif
    int left = 0;
    int right = qrs(0,0);
    RR(seq(left,right),0).array() = RR_gap(0,0);
    for (int i = 0; i < qrs.rows()-1; ++i) {
        left = min(qrs(i,0),qrs(i+1,0));
        right = max(qrs(i,0),qrs(i+1,0));
        RR(seq(left,right),0).array() = RR_gap(i,0);
    }
    RR(seq(qrs(last,0),last),0).array() = RR_gap(last,0);
#ifdef RR_COUNT_LOG_ON
    DEBUG("  RR is :  "<<RR);
    DEBUG("  RR_count end!!  ");
#endif
    return RR;
}


/**
 * 主要参数
 * @param fs 采样频率
 * @param R 延迟因子
 * @param ECG 原始数据 1000*16
 * @param Qm,wm,Qf,wf 离线参数
 * @return Semf 质量最好的滤波后的单通道原始信号，含母心和胎心
 * @return Sef 质量最好的单通道胎儿心电
 * @return Sem 质量最好的单通道母亲心电
 * @return qrsM 母亲心电位置
 * @return qrsf 胎儿心电位置
 * @update 2023/11/22
*/


void online(int &fs,int R,const MatrixXf &ECG,const MatrixXf &Qm,const MatrixXf &wm,const MatrixXf &Qf,const MatrixXf &wf,
            MatrixXf &Semf,MatrixXf &Sem,MatrixXf &Sef,MatrixXi &qrsM,MatrixXi &qrsf,int &offline_on,int &mhr,int &fhr,
            float larger,double &ontime,int num_m,int num_f,MatrixXi &RRm,MatrixXi &RRf,MatrixXf &ar_m,MatrixXf &ar_f){
    ///初始化频率为FS，因后续fs会改变，因此这里需要重新初始化
    fs = FS;
    int offline_on_before = offline_on;
//    if (ECG.rows()!=WINDOW_SIZE || ECG.cols()!= CHANNELS){
//        LOGGER_DEBUG("online error :input data size is wrong!");
//        LOGGER_DEBUG("input data size is:("<<ECG.rows()<<","<<ECG.cols()<<")");
//        LOGGER_DEBUG("(WINDOW_SIZE,CHANNELS) is:("<<WINDOW_SIZE<<","<<CHANNELS<<")");
//        offline_on += 1;
//    }
    if(!ECG.any() || (ECG.array().isNaN().any())){
        LOGGER_DEBUG("online error :input data is all 0 or nan!");
        offline_on += 1;
        return ;
    }
    if(fs!=FS){
        LOGGER_DEBUG("online error :input fs is not FS!");
        LOGGER_DEBUG("input fs is{}",fs);
        LOGGER_DEBUG("FS is{}",FS);
        offline_on += 1;
        return ;
    }
    if(R!=R_DELAY){
        LOGGER_DEBUG("online error :input R is not R_DELAY!");
        LOGGER_DEBUG("input R is{}",R);
        LOGGER_DEBUG("R_DELAY is{}",R_DELAY);
        offline_on += 1;
        return ;
    }
    if((Qm.array().isNaN().any())||(wm.array().isNaN().any())||(Qf.array().isNaN().any())||(wf.array().isNaN().any())||(!Qm.any())||(!Qf.any())||(!wm.any())||(!wf.any())){
        LOGGER_DEBUG("online Qm, wm, Qf, wf error");
        offline_on += 1;
        return ;
    }
    if(num_m<0 || num_m>=CHANNELS || num_f<0 || num_f>=CHANNELS){
        LOGGER_DEBUG("online num_m,num_f error");
        offline_on += 1;
        return ;
    }
#ifdef ONLINE_LOG_ON
    LOGGER_DEBUG("-----------------online begin-----------------");
#endif
    ///母亲和胎儿心拍间隔
    MatrixXi Heart_gap_m,Heart_gap_f;
    ///质量最好通道索引
    int indexm;
    ///母亲全通道心电数据
    MatrixXf Sem_all;
    ///胎儿全通道心电数据
    MatrixXf Sef_all;
    double start = clock();
    ///若FecgImpArtCanc出错，则offline_on_before比offline_on小一
    offline_on_before = offline_on;
    ///去尖峰噪声
    MatrixXf X    =   FecgImpArtCanc(ECG,fs,offline_on);
    // MatrixXf filtered_data = FecgDetrFilt(X, fs);
    X = FecgNotchFilt(X,fs,larger);
#ifdef ONLINE_LOG_ON
    LOGGER_DEBUG("FecgImpArtCanc is right");
#endif
    if (offline_on - offline_on_before){
        LOGGER_DEBUG("FecgImpArtCanc error !!");
        LOGGER_DEBUG("use next-step data to try online!");
        offline_on += 1;
        return;
    }
#ifdef ONLINE_TIME
    double finish0   = clock();
    double duration0 = (double)(finish0 - start)*1000 / CLOCKS_PER_SEC;
    LOGGER_DEBUG("online FecgImpArtCanc time is %f ms\n", duration0);
#endif
    ///低通滤波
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
    LOGGER_DEBUG("larger right");
    ///若yanchibaihua出错，则offline_on_before比offline_on小一
    offline_on_before = offline_on;
    MatrixXf Zm   =   yanchibaihua(X.transpose(),R,Qm,offline_on);
    if ((offline_on - offline_on_before) || Zm.array().isNaN().any()){
        LOGGER_DEBUG("yanchibaihua error !!");
        LOGGER_DEBUG("use next-step data to try online!");
        offline_on += 1;
        return;
    }
#ifdef ONLINE_LOG_ON
    LOGGER_DEBUG("yanchibaihua is right");
#endif
#ifdef ONLINE_TIME
    double start0   = clock();
    duration0 = (double)(start0 - finish0)*1000 / CLOCKS_PER_SEC;
    LOGGER_DEBUG("online yanchibaihua time is %f ms\n", duration0);
#endif
    MatrixXf Se   =   wm*Zm;
    Se=Se.transpose().eval();
    ///扩展信号，主要是扩充数据，可以不需？？看测试结果，在matlab进行本地测试时是可以不用，
    /// 若不需要此函数,将函数注释，将以下的xo替换成Se
//    MatrixXf xo   =   FecgInterp(Se,fs,INTER);
//    Se.resize(0,0);
#ifdef ONLINE_LOG_ON
    DEBUG("< Se.rows():   "<<Se.rows()<<"  Se.cols():   "<<Se.cols());
    LOGGER_DEBUG("mother ica count is right");
#endif
    ///检测母亲心电，输出通道最好的序列
    qrsM =   FecgQRSmDet(Se,fs,indexm);
#ifdef ONLINE_TIME
    finish0   = clock();
    duration0 = (double)(finish0 - start0)*1000 / CLOCKS_PER_SEC;
    LOGGER_DEBUG("online FecgQRSmDet time is %f ms\n", duration0);
#endif
#ifdef ONLINE_LOG_ON
    LOGGER_DEBUG("qrsM:"<<qrsM);
    LOGGER_DEBUG("qrsM.size():"<<qrsM.size());
#endif
    ///由于步长限制，若为1s，则可能母亲心跳只有1次，则不能计算RR值，因此步长取5s，暂且对母亲取窗口得到的数据的最后3个，约2秒，对胎儿取4个，约2秒
    ///母亲心率低于36和高于36*5=180报错
    auto WINDOW_SIZE = FlexMatrix::Earth::Core::EHGCoreConfig::GetInstance().GetOnlineAnalysisSingleChannelSignalWindowsSize() ;
    int mECGmin = int(float(60)/(float(WINDOW_SIZE)/float(FS))*float(MOTHER_THRE));
    int mECGmax = mECGmin*5;
    
    /*if(qrsM.size()<=MOTHER_THRE){
        LOGGER_DEBUG("qrsM:"<<qrsM);
        LOGGER_DEBUG("qrsM.size():"<<qrsM.size());
        LOGGER_DEBUG("mother heart rate <="<<mECGmin<<"times/min");
        LOGGER_DEBUG("use next-step data to try online!");
        offline_on += 1;
        return;
    }
    else if(qrsM.size()>MOTHER_THRE*4){
        LOGGER_DEBUG("qrsM:"<<qrsM);
        LOGGER_DEBUG("qrsM.size():"<<qrsM.size());
        LOGGER_DEBUG("mother heart rate >"<<mECGmax<<"times/min");
        LOGGER_DEBUG("use next-step data to try online!");
        offline_on += 1;
        return;
    }
    else{
        mhr = 1;
        //RRm = RR_count(qrsM,Heart_gap_m,FS,ECG.rows(),mhr);
    }*/
    /*if(mhr<=mECGmin||mhr>=mECGmax){
        LOGGER_DEBUG("mother heart rate is "<<mhr<<" times/min");
        LOGGER_DEBUG("qrsM:"<<qrsM);
        LOGGER_DEBUG("mother heart rate is not in 36-180 times/min";
        LOGGER_DEBUG("use next-step data to try online!");
        offline_on += 1;
        return;
    }*/
#ifdef ONLINE_LOG_ON
    LOGGER_DEBUG("FecgQRSmDet is right");
#endif
    ///输出滤波后的通道质量最好的原始信号
    Semf=X.col(indexm);
    ///若FecgQRSmCanc出错，则offline_on_before比offline_on小一
    offline_on_before = offline_on;
    ///剥离母亲心电信号，同时输出剥离后的和母亲心电
    MatrixXf Xr   =   FecgQRSmCanc(X,qrsM,fs,Sem_all,offline_on,ar_m);
#ifdef ONLINE_TIME
    start0   = clock();
    duration0 = (double)(start0 - finish0)*1000 / CLOCKS_PER_SEC;
    LOGGER_DEBUG("online FecgQRSmCanc time is %f ms\n", duration0);
#endif
    if (offline_on - offline_on_before){
        LOGGER_DEBUG("FecgQRSmCanc in online is wrong");
        LOGGER_DEBUG("use next-step data to try online!");
        offline_on += 1;
        return;
    }
#ifdef ONLINE_LOG_ON
    LOGGER_DEBUG("FecgQRSmCanc is right");
#endif
    ///输出质量最好的母亲心电
    // TODO：选通道的效果有问题，这里需要讨论
    Sem = Sem_all.col(num_m);
    //Sem = Se.col(num_m);
#ifdef ONLINE_LOG_ON
    DEBUG("num_m is right");
#endif
//    Sem = Sem_all;
    Se.resize(0,0);
    ///差分滤波
    //// TODO ：去掉了差分
//    MatrixXf Xr2  =   derivative(Xr,fs);
    MatrixXf Xr2  =   Xr;
#ifdef ONLINE_TIME
    finish0   = clock();
    duration0 = (double)(finish0 - start0)*1000 / CLOCKS_PER_SEC;
    LOGGER_DEBUG("online derivative time is %f ms\n", duration0);
#endif
    ///延迟白化,延迟需不需要，看测试
    MatrixXf Z    =   yanchibaihua(Xr.transpose(),R,Qf,offline_on);
#ifdef ONLINE_TIME
    start0   = clock();
    duration0 = (double)(start0 - finish0)*1000 / CLOCKS_PER_SEC;
    LOGGER_DEBUG("online yanchibaihua time is %f ms\n", duration0);
#endif
#ifdef ONLINE_LOG_ON
    LOGGER_DEBUG("yanchibaihua is right");
//    char * loadpath = "F:/1.txt";
//    file_output(loadpath,Z);
#endif
//    Xr2.resize(0,0);
    ///通过解混向量得到源信号
    MatrixXf Ser  =   (wf*Z).transpose();
    Z.resize(0,0);
#ifdef ONLINE_LOG_ON
//    loadpath = "F:/2.txt";
//    file_output(loadpath,Ser);
    LOGGER_DEBUG("fetal ica count is right");
#endif
    ///检测胎儿心电
    MatrixXf qrsFcfica = FecgQRSfDet(Ser,fs,qrsM.cast<float>(),indexm);
#ifdef ONLINE_TIME
    finish0   = clock();
    duration0 = (double)(finish0 - start0)*1000 / CLOCKS_PER_SEC;
    LOGGER_DEBUG("online FecgQRSfDet time is %f ms\n", duration0);
#endif
#ifdef ONLINE_LOG_ON
    LOGGER_DEBUG("FecgQRSfDet is right");
#endif
    ///胎儿心率低于48和高于48*5=240报错
    int fECGmin = int(float(60)/(float(WINDOW_SIZE)/float(FS))*float(FETAL_THRE));
    int fECGmax = fECGmin*5;
    qrsf=(qrsFcfica*float(fs)).cast<int>();
    
    /*if(qrsf.size()<FETAL_THRE){
        LOGGER_DEBUG("qrsf:"<<qrsf);
        LOGGER_DEBUG("qrsf.size():"<<qrsf.size());
        LOGGER_DEBUG("fetal heart rate <"<<fECGmin<<"times/min");
        LOGGER_DEBUG("use next-step data to try online!");
        offline_on += 1;
        return;
    }
    else if(qrsf.size()>FETAL_THRE*5){
        LOGGER_DEBUG("qrsf:"<<qrsf);
        LOGGER_DEBUG("qrsf.size():"<<qrsf.size());
        LOGGER_DEBUG("fetal heart rate >"<<fECGmax<<"times/min");
        LOGGER_DEBUG("use next-step data to try online!");
        offline_on += 1;
        return;
    }
    else{
        fhr = 2;
        //RRf = RR_count(qrsf,Heart_gap_f,FS,ECG.rows(),fhr);
    }*/
    /*if(fhr<=fECGmin||fhr>=fECGmax){
        LOGGER_DEBUG("fetal heart rate is "<<fhr<<" times/min");
        LOGGER_DEBUG("qrsf:"<<qrsf);
        LOGGER_DEBUG("fetal heart rate is not in 48-240 times/min");
        LOGGER_DEBUG("use next-step data to try online!");
        offline_on += 1;
        return;
    }*/
    ///若FecgQRSfCanc出错，则offline_on_before比offline_on小一
    offline_on_before = offline_on;
    ///胎儿所有通道心电
    // 1. 检查输入矩阵有效性
    if (Xr.size() == 0 || Xr.cols() <= num_f) {
       cerr << "Error: Xr is empty or num_f exceeds columns" << endl;
       offline_on += 1;
        return;
    }

    // 2. 检查胎儿QRS位置有效性
    LOGGER_DEBUG("qrsf.shape is : {} * {} )", qrsf.rows(),qrsf.cols());
    // if (qrsf.size() == 0 || qrsf.minCoeff() < 0 || qrsf.maxCoeff() >= Xr.rows()) {
    //     cerr << "Error: Invalid qrsf indices (min=" << qrsf.minCoeff() 
    //          << ", max=" << qrsf.maxCoeff() << ", Xr.rows=" << Xr.rows() << ")" << endl;
    //     offline_on += 1;
    //     return;
    // }
    if (qrsf.size() == 0) {
        cerr << "Error: Invalid qrsf indices ( Xr.rows = " << Xr.rows() << ")" << endl;
        offline_on += 1;
        return;
    }
    else if ( qrsf.minCoeff() < 0 || qrsf.maxCoeff() >= Xr.rows()) {
        cerr << "Error: Invalid qrsf indices (min=" << qrsf.minCoeff() 
             << ", max=" << qrsf.maxCoeff() << ")" << endl;
        offline_on += 1;
        return;
    }

    // 3. 检查采样率合法性
    if (fs <= 0 || fs > 10000) { // 假设合理采样率上限为10kHz
        cerr << "Error: Invalid fs=" << fs << endl;
        offline_on += 1;
        return;
    }
// 4. 计算RR间期（新增有效性检查）
MatrixXf rr_intervals = diff(qrsf.cast<float>());
if (rr_intervals.size() < 2) {  // 至少需要2个QRS点计算间期
    cerr << "Insufficient QRS points for RR calculation" << endl;
    offline_on += 1;
    return;
}

MatrixXf rr_seconds = rr_intervals / fs;
float RRmean = rr_seconds.mean();

// 5. RR间期生理限制（新增）
if (RRmean <= 0.25f || RRmean > 1.5f) {  // 40-240 BPM
    cerr << "Abnormal RRmean: " << RRmean << " (expected:0.25-1.5s)" << endl;
    offline_on += 1;
    return;
}

// 6. 窗口参数计算（新增最小点数保护）
int npp = max(10, static_cast<int>(floor(0.15 * fs)));  // 前窗≥10点
int npd = max(10, static_cast<int>(floor(min(0.35, 0.8*(RRmean-0.1)) * fs))); // 后窗≥10点

// 7. 最终参数验证（保留您的检查）
if (npp <= 0 || npd <= 0) {  // 理论上不会触发，因有max(10,...)
    cerr << "Invalid window params after protection" << endl;
    offline_on += 1;
    return;
}
    // // 4. 
    // MatrixXf rr_intervals = diff(qrsf.cast<float>());  // 获取相邻qrsf的索引差
    // MatrixXf rr_seconds = rr_intervals / fs;          // 转换为秒单位
    // float RRmean = rr_seconds.mean();
    // int npp = static_cast<int>(floor(0.15 * fs));
    // int npd = static_cast<int>(floor(min(0.35, 0.8*(RRmean-0.1)) * fs));
    // if (npp <= 0 || npd <= 0) {
    //     cerr << "Error: Invalid npp=" << npp << " or npd=" << npd 
    //          << " (RRmean=" << RRmean << ")" << endl;
    //     offline_on += 1;
    //     return;
    // }
    FecgQRSfCanc(Xr.col(num_f),qrsf,fs,Sef_all,offline_on,ar_f);
#ifdef ONLINE_TIME
    start0   = clock();
    duration0 = (double)(start0 - finish0)*1000 / CLOCKS_PER_SEC;
    LOGGER_DEBUG("online FecgQRSfCanc time is %f ms\n", duration0);
#endif
    if (offline_on - offline_on_before){
        LOGGER_DEBUG("FecgQRSfCanc in online is wrong");
        LOGGER_DEBUG("use next-step data to try online!");
        offline_on += 1;
        return;
    }
#ifdef ONLINE_LOG_ON
//    loadpath = "F:/3.txt";
//    file_output(loadpath,Sef_all);
    LOGGER_DEBUG("FecgQRSfCanc is right");
#endif
    Xr.resize(0,0);

//    indexf = Ser_tmp.maxCoeff() ;
//    std::ptrdiff_t  i ,j;
//    Ser_tmp.maxCoeff(&i,&j) ;
//    MatrixXf::Index   maxIndex;
//    Ser_tmp.maxCoeff(&maxIndex);
    Sef=Sef_all;
//    LOGGER_DEBUG("qrsM"<<qrsM);
//    LOGGER_DEBUG("qrsFcfica"<<qrsFcfica);
    double finish   = clock();
    double duration = (double)(finish - start) / CLOCKS_PER_SEC;
    ontime += duration;
    LOGGER_DEBUG("online success!") ;
    LOGGER_DEBUG("online time is {} seconds", duration);
    // 计算胎心率（fhr），以每分钟心跳数（BPM）为单位
    // 计算母心率（mhr），以每分钟心跳数（BPM）为单位
    if (qrsM.size() >= 2) {
        MatrixXf rr_intervals_m = diff(qrsM.cast<float>());
        float rr_mean_m = rr_intervals_m.mean() / fs; // 单位：秒
        if (rr_mean_m > 0) {
            mhr = static_cast<int>(60.0 / rr_mean_m);
        } else {
            mhr = 0;
        }
    } else {
        mhr = 0;
    }
        MatrixXf rr_intervals_f = diff(qrsf.cast<float>());
        float rr_mean_f = rr_intervals_f.mean() / fs; // 单位：秒
        if (rr_mean_f > 0) {
            fhr = static_cast<int>(60.0 / rr_mean_f); // 60秒除以平均RR间期
        } else {
            fhr = 0;
        }
    
    
}

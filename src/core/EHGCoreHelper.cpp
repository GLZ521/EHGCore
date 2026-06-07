#include "core/EHGCoreHelper.h"
#include "EHGCore.h"
#include "EHGFeature.h"
#include "common/logger.h"
#include "offline.h"
#include "utils/FilterUtils.h"
#include "core/hr/offline_sliding/qrs/SourceDeduplicator.h"
#include <memory>

#ifdef __linux__
#include <unistd.h>
#endif
#include "core/config/EHGCoreConfig.h"
#include "online.h"
#include "PostProcessing.h"
#include "qrs_waveform.h"
#include "warning.h"
#include "core/etoco/ElectrodeCoords.h"
//#include "spatial_amplitude_consist.h"
//#include "PCA.h"
#include "core/etoco/PcaFusionOptimized.h"
#include <fstream>
#include <iomanip>
#include <vector>
#include <string>
#include <algorithm>
#include <cmath>
#include "preprocessUC.h"
#include "core/etoco/EtocoCore.h"
#include <unistd.h>
#include <limits.h>
#include "MotionDetector.h"
#include "Downsample.h"
#include <deque>
#include <numeric>




namespace FlexMatrix::Earth::Core{


EHGCoreHelper::EHGCoreHelper()
{
    // isTrainingSuccess_ = false ;
}

EHGCoreHelper &EHGCoreHelper::GetInstance()
{
    static EHGCoreHelper instance;
    return instance;
}

void EHGCoreHelper::Precompute()
{
    Etoco::EtocoCore::GetInstance().PrecomputeSpatialKernel();
}

EHGCoreHelper::DeduplicateResult EHGCoreHelper::DeduplicateSources(
    const Eigen::MatrixXd& sources,
    double corr_th,
    int fs)
{
    return OfflineSliding::SourceDeduplicator::Deduplicate(sources, corr_th, fs);
}

int EHGCoreHelper::Training(const Eigen::MatrixXd &signals, int fs) 
{
    try {
        offline_result_ = processor_.Process(signals, fs);
        return 0;  // 成功
    } catch (const std::exception& e) {
        LOGGER_ERROR("OfflineSlidingProcessor failed: {}", e.what());
        return -1;  // 失败
    }
    // offline_result 包含有胎心的数据，母心的数据，分离后的胎母心肌电
}

// int EHGCoreHelper::Inference(const Eigen::MatrixXf &signals,EHGFeature &feature)
// {
//     int fs = EHGCoreConfig::GetInstance().GetSamlingFrequency() ;
//     int mhr ;
//     int fhr ;
//     Eigen::MatrixXf Semf ;
//     Eigen::MatrixXi RRm ;
//     Eigen::MatrixXi RRf ;
//     Eigen::MatrixXf Sem ;
//     Eigen::MatrixXf Sef ;
//     Eigen::MatrixXf Qm = trainedParameters_.GetQm() ;
//     Eigen::MatrixXf wm  = trainedParameters_.GetWm() ;
//     Eigen::MatrixXf Qf = trainedParameters_.GetQf() ;
//     Eigen::MatrixXf Wf  = trainedParameters_.GetWf() ;
//     std::vector<float> sp_m;  // 母亲信号片段（时间序列）
//     std::vector<float> sp_f;
//     float larger = 0;
//     double ontime = 0;
//     int Length = 0;
//     int last_offline_on = offline_on ;
//     int num_m = trainedParameters_.GetNumM() ;
//     int num_f = trainedParameters_.GetNumF() ;
//     online(fs, R_DELAY, signals, Qm, wm, Qf, Wf, Semf, Sem, Sef, qrsM, qrsf,offline_on,mhr,fhr,larger,ontime,num_m,num_f,RRm,RRf,ar_m,ar_f);
//     online_num_ ++;
//     if(last_offline_on != offline_on)
//     {
//         online_wrong_num_ ++;
//     }else{
//         Montage(feature,mhr1,fhr1);
//         feature.SetMotherHeartRate(mhr1);
//         feature.SetFetalHeartRate(fhr1);
//         Length = WINDOW_STEP * (online_wrong_num_ + 1);
//         rebuild(sp_m,sp_f,Length,EXLen_m_,EXLen_f_,Next_EXlen_m_,Next_EXlen_f_);
//         if(!sp_m.empty()){
//             feature.SetMECG(sp_m);
//         }
//         if(!sp_f.empty()){
//             feature.SetFECG(sp_f);
//         }
//         EXLen_m_ = Next_EXlen_m_;
//         EXLen_f_ = Next_EXlen_f_;
//         online_wrong_num_ = 0;    
//         if(qrsf_all.size() == 0 || qrsM_all.size() == 0){
//         }else{
//             warn_i++;
//             if(warn_i > 10){
//                 warn_i = 0;
//                 std::vector<WaringFeature> warning_flags;
//                 int stop_time = 20000;
//                 Warn(M_max,M_min,f_max,f_min,stop_time,contraction_events,warning_flags);
//                 feature.SetWaning(warning_flags) ;
//             }
//         }
//     }

//     return offline_on ;
// }

// void EHGCoreHelper::Montage(EHGFeature &feature,float &mhr,float &fhr)
// {
//     int last_len = (offline_num_+online_num_-2)*config_.GetOnlineStep();
//     mhr = 0,fhr = 0;
//     int  data_step = WINDOW_STEP * (online_wrong_num_ + 1);
//     if(new_size_m == 0){
//         new_size_m = filterAndAppendQRS1(qrsM, qrsM_all, last_len, int(ECG_OUT / WINDOW_STEP),ECG_OUT + WINDOW_STEP + WINDOW_EX, new_size_m, 1);
//     }else{
//         new_size_m = filterAndAppendQRS1(qrsM, qrsM_all, last_len, online_wrong_num_,data_step + WINDOW_EX, new_size_m, 1);
//     }
//     if (new_size_f == 0) {
//         new_size_f = filterAndAppendQRS1(qrsf, qrsf_all, last_len, int(ECG_OUT / WINDOW_STEP),ECG_OUT + WINDOW_STEP + WINDOW_EX, new_size_f, 0);
//         new_size_f = filterAndAppendQRS1(qrsf, qrsf_all, last_len, int(ECG_OUT / WINDOW_STEP) - 1,ECG_OUT + WINDOW_STEP + WINDOW_EX, new_size_f, 0);
//         new_size_f = filterAndAppendQRS1(qrsf, qrsf_all, last_len, int(ECG_OUT / WINDOW_STEP) - 2,ECG_OUT + WINDOW_STEP + WINDOW_EX, new_size_f, 0);
//         complementRecentRRIntervals(qrsf_all, new_size_f, FETAL_IDEAL_INTERVAL,FETAL_MIN_INTERVAL, 0);
//     } else{
//         new_size_f = filterAndAppendQRS1(qrsf, qrsf_all, last_len, online_wrong_num_,data_step + WINDOW_EX, new_size_f, 0);
//         new_size_f = filterAndAppendQRS1(qrsf, qrsf_all, last_len, online_wrong_num_ - 1,data_step + WINDOW_EX, new_size_f, 0);
//         new_size_f = filterAndAppendQRS1(qrsf, qrsf_all, last_len, online_wrong_num_ - 2,data_step + WINDOW_EX, new_size_f, 0);
//         complementRecentRRIntervals(qrsf_all, new_size_f + 2,FETAL_IDEAL_INTERVAL, FETAL_MIN_INTERVAL,0);
//     }
//     online_wrong_num_ = 0;
//     if(qrsf_all.size() >= 15){
//         ArrayXi last_13(13);
//         int si = qrsf_all.size();
//         for (int i=0;i<13;i++)
//         {
//             last_13(i) = qrsf_all(si-15+i,0);
//         }
//         ArrayXi deltas(12);
//         for (int i = 0; i < 12; ++i) {
//             deltas[i] = last_13[i + 1] - last_13[i];
//         }
//         int min_idx, max_idx;
//         deltas.minCoeff(&min_idx);
//         deltas.maxCoeff(&max_idx);
//         VectorXi delta_vec = deltas.matrix().cast<int>();
//         int idx_small = std::min(min_idx, max_idx);
//         int idx_large = std::max(min_idx, max_idx);
//         if (idx_small == idx_large){
//             idx_small = (idx_small + 1) % 12;
//         }
//         Eigen::VectorXi new_delta_vec(delta_vec.size() - 2);
//         int new_idx = 0;
//         for (int i = 0; i < delta_vec.size(); ++i) {
//             if (i != idx_large && i != idx_small) {
//                 new_delta_vec(new_idx++) = delta_vec(i);
//             }
//         }
//         delta_vec = new_delta_vec;
//         fhr = 200.0/(delta_vec.sum() / 10.0)*60.0;
//     }
//     if(qrsM_all.size() >= 15){
//         ArrayXi last_13(13);
//         int si = qrsM_all.size();
//         for (int i=0;i<13;i++)
//         {
//             last_13(i) = qrsM_all(si-15+i,0);
//         }
//         ArrayXi deltas(12);
//         for (int i = 0; i < 12; ++i) {
//             deltas[i] = last_13[i + 1] - last_13[i];
//         }
//         int min_idx, max_idx;
//         deltas.minCoeff(&min_idx);
//         deltas.maxCoeff(&max_idx);
//         VectorXi delta_vec = deltas.matrix().cast<int>();
//         int idx_small = std::min(min_idx, max_idx);
//         int idx_large = std::max(min_idx, max_idx);
//         if (idx_small == idx_large){
//             idx_small = (idx_small + 1) % 12;
//         }
//         Eigen::VectorXi new_delta_vec(delta_vec.size() - 2);
//         int new_idx = 0;
//         for (int i = 0; i < delta_vec.size(); ++i) {
//             if (i != idx_large && i != idx_small) {
//                 new_delta_vec(new_idx++) = delta_vec(i);
//             }
//         }
//         delta_vec = new_delta_vec;
//         mhr = 200.0/(delta_vec.sum() / 10.0)*60.0;
//     }
//     //LOGGER_DEBUG("mhr:{}", mhr);
//     //LOGGER_DEBUG("fhr:{}", fhr);
//     // printf("mhr:%f\n",mhr);
//     // printf("fhr:%f\n",fhr);
   
//     //LOGGER_DEBUG("qrsM_all:{}", qrsM_all);
//     //std::cout << "qrsM_all:\n" << qrsM_all << std::endl;
//     //std::cout << "qrsf_all:\n" << qrsf_all << std::endl;
//     // std::cout << "last_len:" << last_len << std::endl;
//     qrsM.resize(0, 0);
//     qrsf.resize(0, 0);
// }

// void EHGCoreHelper::rebuild(std::vector<float> &sp_m,std::vector<float> &sp_f,int Length,int EXLen_m,int EXLen_f,int &Next_EXlen_m,int &Next_EXlen_f)
// {
//     MatrixXf st_qrsf1 = buildStandardTemplate(ar_f, FS, 40.0f);
//     MatrixXf st_qrsM1 = buildStandardTemplate(ar_m, FS, 40.0f);
//     int kk = 0;
//     int should_save1 = should_save_new_waveform(
//         st_qrsf,
//         st_qrsf1,
//         config
//     );
//     int should_save2 = should_save_new_waveform(
//         st_qrsM,
//         st_qrsM1,
//         config
//     );
//     if(should_save1){
//         st_qrsf = st_qrsf1;
//     }
//     if(should_save2){
//         st_qrsM = st_qrsM1;
//     }
//     LOGGER_DEBUG("st_qrsM.size():{}", st_qrsM.size());
//     LOGGER_DEBUG("st_qrsf.size():{}", st_qrsf.size());
//     MatrixXf last_x_rows_m,x_rows_m,last_x_rows_f,x_rows_f;
//     MatrixXf sp_m_ = MatrixXf::Zero(Length, 1);
//     MatrixXf sp_f_ = MatrixXf::Zero(Length, 1);
//     int last_len = (offline_num_+online_num_-3)*config_.GetOnlineStep();
//     int data_step = WINDOW_STEP * (online_wrong_num_ + 1);
//     int low_ = last_len + ECG_OUT;
//     int high_ = low_ + data_step;
//     if(EXLen_m != 0){
//         last_x_rows_m = st_qrsM.bottomRows(EXLen_m);
//         sp_m_.middleRows(0,EXLen_m) = last_x_rows_m;
//     }
//     if(EXLen_f != 0){
//         last_x_rows_f = st_qrsM.bottomRows(EXLen_f);
//         sp_f_.middleRows(0,EXLen_f) = last_x_rows_f;
//     }
//     if(qrsM_all.size()<12){ 
//         // LOGGER_DEBUG("qrsM_all.size():{}", qrsM_all.size());
//         // LOGGER_DEBUG("st_qrsM:\n{}", st_qrsM);
//         for(int i=0;i<qrsM_all.size();i++){
//             if(i != 0 ){
//                 if(((qrsM_all(i,0)-qrsM_all(i-1,0))<MOTHER_MIN_INTERVAL) && kk == 1){
//                     kk = 0;
//                     continue;
//                 }
//             }
//             kk = 0;
//             if((EXLen_m != 0) && (qrsM_all(i,0)-low_)<20){
//                 continue;
//             }
//             if(qrsM_all(i,0) >= low_ && qrsM_all(i,0) < high_){
//                 kk = 1;
//                 int lo = qrsM_all(i,0) - low_; 
//                 if((high_-qrsM_all(i,0))<40){
//                     Next_EXlen_m = qrsM_all(i,0)+40-high_;
//                     int ll = high_-qrsM_all(i,0);
//                     x_rows_m = st_qrsM.middleRows(0,ll);
//                     sp_m_.middleRows(lo,ll) = x_rows_m;
//                 }else{
//                     sp_m_.middleRows(lo,40) = st_qrsM;
//                 }
//             }
//         }
//     }
//     else{
//         int sz = qrsM_all.size();
//         for(int i=0;i<12;i++){
//             if((sz-i-1) != 0){
//                 if(((qrsM_all(sz-1-i,0)-qrsM_all(sz-2-i,0))<MOTHER_MIN_INTERVAL) && kk){
//                     kk = 0;
//                     continue;
//                 }
//             }
//             kk = 0;
//             if((EXLen_m != 0) && (qrsM_all(sz-1-i,0)-low_)<20){
//                 continue;
//             }
//             if(qrsM_all(sz-1-i,0) >= low_ && qrsM_all(sz-1-i,0) < high_){
//                 kk = 1;
//                 int lo = qrsM_all(sz-1-i,0) - low_; 
//                 if((high_-qrsM_all(sz-1-i,0))<40){
//                     Next_EXlen_m = qrsM_all(sz-1-i,0)+40-high_;
//                     int ll = high_-qrsM_all(sz-1-i,0);
//                     x_rows_m = st_qrsM.middleRows(0,ll);
//                     sp_m_.middleRows(lo,ll) = x_rows_m;
//                 }else{
//                     sp_m_.middleRows(lo,40) = st_qrsM;
//                 }
//             }
//         }
//     }

//     if(qrsf_all.size()<12)
//     {
//         for(int i=0;i<qrsf_all.size();i++){
//             if(i != 0 ){
//                 if(((qrsf_all(i,0)-qrsf_all(i-1,0))<FETAL_MIN_INTERVAL) && kk == 1){
//                     kk = 0;
//                     continue;
//                 }
//             }
//             kk = 0;
//             if((EXLen_f != 0) && (qrsf_all(i,0)-low_)<20){
//                 continue;
//             }
//             if(qrsf_all(i,0) >= low_ && qrsf_all(i,0) < high_){
//                 kk = 1;
//                 int lo = qrsf_all(i,0) - low_; 
//                 if((high_-qrsf_all(i,0))<40){
//                     Next_EXlen_f = qrsf_all(i,0)+40-high_;
//                     int ll = high_-qrsf_all(i,0);
//                     x_rows_f = st_qrsM.middleRows(0,ll);
//                     sp_f_.middleRows(lo,ll) = x_rows_f;
//                 }else{
//                     sp_f_.middleRows(lo,40) = st_qrsM;
//                 }
//             }
//         }
//     }else{
//         int sz = qrsf_all.size();
//         for(int i=0;i<12;i++){
//             if((sz-i-1) != 0){
//                 if(((qrsf_all(sz-1-i,0)-qrsf_all(sz-2-i,0))<FETAL_MIN_INTERVAL) && kk == 1){
//                     kk = 0;
//                     continue;
//                 }
//             }
//             kk = 0;
//             if((EXLen_f != 0) && (qrsf_all(sz-i-1,0)-low_)<20){
//                 continue;
//             }
//             if(qrsf_all(sz-1-i,0) >= low_ && qrsf_all(sz-1-i,0) < high_){
//                 kk = 1;
//                 int lo = qrsf_all(sz-1-i,0) - low_; 
//                 if((high_-qrsf_all(sz-1-i,0))<40){
//                     Next_EXlen_f = qrsf_all(sz-1-i,0)+40-high_;
//                     int ll = high_-qrsf_all(sz-1-i,0);
//                     x_rows_f = st_qrsM.middleRows(0,ll);
//                     sp_f_.middleRows(lo,ll) = x_rows_f;
//                 }else{
//                     sp_f_.middleRows(lo,40) = st_qrsM;
//                 }
//             }
//         }
//     }
//     sp_m.assign(sp_m_.data(), sp_m_.data() + sp_m_.size());
//     sp_f.assign(sp_f_.data(), sp_f_.data() + sp_f_.size());
//     if(Next_EXlen_m > 40){
//         Next_EXlen_m = 0;
//     }
//     if(Next_EXlen_f > 40){
//         Next_EXlen_f = 0;
//     }
// }

int EHGCoreHelper::Warn(const float &M_max,const float &M_min,const float &f_max,const float &f_min,int &stop_time,Eigen::MatrixXd& contraction_events,std::vector<WaringFeature> &warning_flags)
{
    warning_flags = warning_all_vector(FS, qrsf_all,qrsM_all,contraction_events,M_max, M_min, f_max, f_min);
    int last_len = (offline_num_+online_num_)*config_.GetOnlineStep();
    int Warn_max = 0;
    int si = qrsf_all.size();
    if (si != 0){
        int last_ar = qrsf_all((si-1),0);
        if((last_len - last_ar) > stop_time){
            Warn_max = 1;
        }
    }
    for(auto &waring : warning_flags){
        if(WarningType::MOTHER_HRT == waring.GetWaringType()){
            if(mhr1 > M_max){
                waring.SetWarningParameter(std::make_shared<WarningMotherHRTParameter>(false)) ;
            }else if(mhr1 < M_min)
            {
                waring.SetWarningParameter(std::make_shared<WarningMotherHRTParameter>(true)) ;
            }else{
                waring.SetIsWarning(false) ;
            }
        }

        if(WarningType::FETAL_HRT == waring.GetWaringType()){
            if(fhr1 > f_max){
                waring.SetWarningParameter(std::make_shared<WarningFetalHRTParameter>(false)) ;
            }else if(fhr1 < f_min)
            {
                waring.SetWarningParameter(std::make_shared<WarningFetalHRTParameter>(true)) ;
            }else{
                waring.SetIsWarning(false) ;
            }
        }
    }
    // if(mhr1 > M_max || mhr1 < M_min){
    //     warning_flags[1] = 1;
    // }else{
    //     warning_flags[1] = 0;
    // }
    // if(fhr1 > f_max || fhr1 < f_min){
    //     warning_flags[0] = 1;
    // }else{
    //     warning_flags[0] = 0;
    // }
    return Warn_max;
}

/**
 @param [out] index_vetor1 参考具体实�?
 @param [in] mod 评分方法  0:是fischer,1:Krebs ,2: 是NST,3: CST
 @param [in] fmove_events 胎动，一列的矩阵，为胎动时间，输入最好是胎动结束时间 2*n
 @param [in] contraction_events 宫缩信息，两列的矩阵，第一列为宫缩开始时间，第二列为宫缩持续时间，每一行对应一个宫缩事件
 */
int EHGCoreHelper::score(std::vector<double> &index_vetor1,int mod,const Eigen::MatrixXd& fmove_events,Eigen::MatrixXd& contraction_events)
{
      std::vector<double>index_1 = index_vector(FS,qrsf_all,contraction_events,fmove_events);
      if(mod == 0){//Fischer
        index_vetor1[0] = index_1[0];//基线
        index_vetor1[1] = index_1[1];//摆动幅度
        index_vetor1[2] = index_1[12];//胎动后加速评�?
        index_vetor1[3] = index_1[8];//胎动频率
        //以下为减�?
        for(int i=0;i<5;i++){
            index_vetor1[4+i] = index_1[3+i];
        }
      }
    if(mod == 1){//Krebs
        index_vetor1[0] = index_1[0];//基线
        index_vetor1[1] = index_1[1];//摆动幅度
        index_vetor1[2] = index_1[9];//加速类�?
        //以下为减�?
        for(int i=0;i<5;i++){
        index_vetor1[3+i] = index_1[3+i];
        }
    }
    if(mod == 2){//NST
        index_vetor1[0] = index_1[0];//基线
        index_vetor1[1] = index_1[1];//摆动幅度
        index_vetor1[2] = index_1[10];//加速时�?
        index_vetor1[3] = index_1[11];//加速幅�?
        index_vetor1[4] = index_1[8];//胎动频率
    }
    if(mod == 3){//CST
        index_vetor1[0] = index_1[0];//基线
        index_vetor1[1] = index_1[1];//摆动幅度
        index_vetor1[2] = index_1[2];//摆动频率
        index_vetor1[3] = index_1[13];//加速频�?,单位为每20分钟
        //以下为减�?
        for(int i=0;i<5;i++){
            index_vetor1[4+i] = index_1[3+i];
        }
    }
    return 0;
}

int EHGCoreHelper::GetETOCO(const Eigen::MatrixXf &signals,EHGFeature &feature)  
{
    return Etoco::EtocoCore::GetInstance().GetETOCO(signals, feature);
}

int EHGCoreHelper::DetectFetalMovementDetect(const std::vector<double> &ax,const std::vector<double> &ay,const std::vector<double> &az,const std::vector<double> &gx,const std::vector<double> &gy,const std::vector<double> &gz)
{
    // NOTE: ax,ay,az 都是25的窗口，5的步�?,调用函数返回是否有胎动，如果有胎动返�?1，没有返�?0
    int fs = 50;
    int win_size = int(0.5 * fs);
    int step = int(0.1 * fs);    
    // vector<vector<double>> table;
    // vector<vector<double>> imu;
    // size_t n = ax.size();  // ����6������������ͬ
    // table.reserve(n);

    // for (size_t i = 0; i < n; ++i) {
    //     table.push_back({ax[i], ay[i], az[i], gx[i], gy[i], gz[i]});
    // }
    // imu = downsample(table, 4);
    // MotionDetector detector(fs, win_size, step);
    // auto segments = detector.detect(imu.col(0), imu.col(1), imu.col(2), imu.col(3), imu.col(4), imu.col(5));
    // if(!segments.empty())
    //     return 1;
    // else
    //     return 0 ;
    // }
    int prev_len = 0;  // ѭ�����ʼ��
    MotionDetector detector(fs, win_size, step);
    auto segments = detector.detect(ax, ay, az, gx, gy, gz);
     
        int curr_len = segments.size();
        if (curr_len != prev_len) {
            if (segments.size() >= 2) {
            const auto& seg = segments[segments.size() - 2];
            cout << "Previous motion segment:" << endl;
            cout << "  start: " << seg.start_time
                << "s, end: " << seg.end_time
                << "s, duration: " << seg.duration << "s," 
                <<"number:"<<curr_len-1<<endl;
            } 
            
            prev_len = curr_len;
        }
    if(!segments.empty())
        return 1;
    else
        return 0 ;
}
void EHGCoreHelper::reset_for_next_test()
{
}
bool EHGCoreHelper::SetRuntimeFolder(const std::string &runtimeFolder) 
{
    (void)runtimeFolder;
    return true ;
}

void EHGCoreHelper::PopulateFeatureFromOfflineResult(EHGFeature &feature, int fs)
{
    const auto& res = offline_result_;

    // -------- 胎儿QRS (替代原 qrsf_all) --------
    feature.SetQrsf(res.qrs_global_rrfix);

    // -------- 母亲QRS (替代原 qrsM_all) --------
    feature.SetQrsMaternal(res.qrs_maternal_global);

    // -------- 胎儿ECG波形 (替代原 rebuild sp_f) --------
    {
        const int N = static_cast<int>(res.fecg_full.size());
        std::vector<float> fecg_vec(N, 0.0f);
        for (int i = 0; i < N; ++i) {
            double v = res.fecg_full(i);
            fecg_vec[i] = std::isfinite(v) ? static_cast<float>(v) : 0.0f;
        }
        feature.SetFECG(fecg_vec);
    }

    // -------- 母亲ECG波形 (替代原 rebuild sp_m) --------
    {
        const int N = static_cast<int>(res.mecg_full.size());
        std::vector<float> mecg_vec(N, 0.0f);
        for (int i = 0; i < N; ++i) {
            double v = res.mecg_full(i);
            mecg_vec[i] = std::isfinite(v) ? static_cast<float>(v) : 0.0f;
        }
        feature.SetMECG(mecg_vec);
    }

    // -------- FHR曲线 (替代原 Montage 瞬时心率) --------
    {
        const int M = static_cast<int>(res.fhr_grid_final.size());
        std::vector<float> fhr_vec(M, 0.0f);
        for (int i = 0; i < M; ++i) {
            double v = res.fhr_grid_final(i);
            fhr_vec[i] = std::isfinite(v) ? static_cast<float>(v) : 0.0f;
        }
        feature.SetFhrCurve(fhr_vec);
    }

    // -------- FHR时间轴 --------
    {
        const int M = static_cast<int>(res.t_grid.size());
        std::vector<float> t_vec(M, 0.0f);
        for (int i = 0; i < M; ++i) {
            t_vec[i] = static_cast<float>(res.t_grid(i));
        }
        feature.SetFhrTimeAxis(t_vec);
    }

    // -------- 胎儿中位心率 (替代原 Montage fhr) --------
    if (res.qrs_global_rrfix.size() >= 2) {
        std::vector<double> rr_f;
        rr_f.reserve(res.qrs_global_rrfix.size() - 1);
        for (size_t i = 1; i < res.qrs_global_rrfix.size(); ++i) {
            rr_f.push_back(static_cast<double>(
                res.qrs_global_rrfix[i] - res.qrs_global_rrfix[i - 1]));
        }
        std::sort(rr_f.begin(), rr_f.end());
        double med_rr = rr_f[rr_f.size() / 2];
        float fhr = (med_rr > 0) ? static_cast<float>(60.0 * fs / med_rr) : 0.0f;
        feature.SetFhrFromQrs(fhr);
        feature.SetFetalHeartRate(static_cast<int>(std::round(fhr)));
    }

    // -------- 母亲中位心率 (替代原 Montage mhr) --------
    if (res.qrs_maternal_global.size() >= 2) {
        std::vector<double> rr_m;
        rr_m.reserve(res.qrs_maternal_global.size() - 1);
        for (size_t i = 1; i < res.qrs_maternal_global.size(); ++i) {
            rr_m.push_back(static_cast<double>(
                res.qrs_maternal_global[i] - res.qrs_maternal_global[i - 1]));
        }
        std::sort(rr_m.begin(), rr_m.end());
        double med_rr = rr_m[rr_m.size() / 2];
        float mhr = (med_rr > 0) ? static_cast<float>(60.0 * fs / med_rr) : 0.0f;
        feature.SetMhrFromQrs(mhr);
        feature.SetMotherHeartRate(static_cast<int>(std::round(mhr)));
    }
}

// ============================================================
//  增量模式接口
// ============================================================

int EHGCoreHelper::InitAndProcessFirstWindow(
    const Eigen::MatrixXd& first_window, int fs)
{
    try {
        processor_.Init(fs);
        processor_.ProcessOneWindow(first_window);
        inference_count_ = 0;
        incremental_fs_ = fs;
        return 0;
    } catch (const std::exception& e) {
        LOGGER_ERROR("InitAndProcessFirstWindow failed: {}", e.what());
        return -1;
    }
}

int EHGCoreHelper::Inference(const Eigen::MatrixXd& ecg_win, EHGFeature& feature)
{
    LOGGER_DEBUG("Inference") ;
    try {
        if (ecg_win.rows() == 0 || ecg_win.cols() == 0) {
            LOGGER_ERROR("Inference called with empty input window");
            return -2;
        }

        if (!processor_.IsInitialized()) {
            int fs = config_.GetSamlingFrequency();
            processor_.Init(fs);
            incremental_fs_ = fs;
            inference_count_ = 0;
        }

        auto win_result = processor_.ProcessOneWindow(ecg_win);
        inference_count_++;

        // 从 Config 读取 Part B 运行间隔
        int part_b_interval = config_.GetPartBInterval();
        if (part_b_interval < 1) part_b_interval = 4;

        if (inference_count_ % part_b_interval == 0) {
            offline_result_ = processor_.RunPostProcessing();
            PopulateFeatureFromOfflineResult(feature, incremental_fs_);
        }
        return win_result.valid ? 0 : 1;  // 0=成功, 1=本窗无有效源但不报错
    } catch (const std::exception& e) {
        LOGGER_ERROR("Inference failed: {}", e.what());
        return -1;
    }
}

int EHGCoreHelper::Finalize(EHGFeature& feature)
{
    try {
        if (!processor_.IsInitialized()) {
            LOGGER_ERROR("Finalize called before Init");
            return -1;
        }
        offline_result_ = processor_.Finalize();
        PopulateFeatureFromOfflineResult(feature, incremental_fs_);
        return 0;
    } catch (const std::exception& e) {
        LOGGER_ERROR("Finalize failed: {}", e.what());
        return -1;
    }
}

}


#include "core/EHGCoreHelper.h"
#include "EHGCore.h"
#include "EHGFeature.h"
#include "common/logger.h"
#include "offline.h"
#include <memory>

#ifdef __linux__
#include <unistd.h>
#endif
#include "core/config/EHGCoreConfig.h"
#include "online.h"
#include "PostProcessing.h"
#include "qrs_waveform.h"
#include "warning.h"
#include <fstream>
#include <iomanip>
#include <vector>
#include <string>
#include "preprocessUC.h"
#include "extract_etoco.h"
#include <unistd.h>
#include <limits.h>
#include "MotionDetector.h"
#include "Downsample.h"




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

#if 0
void EHGCoreHelper::file_output(const std::string &savepath, 
    const std::vector<float> &vec, 
    const std::string &delimiter) {
    std::ofstream ofs(savepath);
    if (!ofs.is_open()) {  // 注意：原代码 if (ofs.is_open()) 逻辑反了！应判断“是否打开失败�?
    SPDLOG_DEBUG("无法打开输出文件：{}", savepath);
    return;
    }
// 版本2：每行一个元素（取消注释后使用）
for (size_t i = 0; i < vec.size(); ++i) {
    ofs << vec[i] << "\n";
}

ofs.close();
}

// 新增重载函数：处�? Eigen::MatrixXi
void EHGCoreHelper::file_output1(const std::string &savepath, 
                const Eigen::MatrixXi &mat, 
                const std::string &delimiter) {
    std::ofstream ofs(savepath);
    if (!ofs.is_open()) {  
        SPDLOG_DEBUG("无法打开输出文件：{}", savepath);
        return;
    }

    // 遍历矩阵的每一�?
    for (int row = 0; row < mat.rows(); ++row) {
        // 遍历当前行的每一�?
        for (int col = 0; col < mat.cols(); ++col) {
            ofs << mat(row, col);  // 写入矩阵元素
            // 列分隔符：最后一个元素除�?
            if (col != mat.cols() - 1) {
                ofs << delimiter;
            }
        }
        ofs << "\n";  // 行结束，换行
    }

    ofs.close();
}

#endif

int EHGCoreHelper::Training(const Eigen::MatrixXf &signals) 
{
    auto &config = EHGCoreConfig::GetInstance() ;
    
    MatrixXf wm,wf,Qm(CHANNELS*(2*R_DELAY+1),CHANNELS*(2*R_DELAY+1)),Qf(CHANNELS*(2*R_DELAY+1),CHANNELS*(2*R_DELAY+1));
    int offline_on ;
    float larger = 0;
    double offtime = 0;
    int num_m=0,num_f=0;
    int fs = config.GetSamlingFrequency() ;
    int R = config.GetRDelay() ;
    // offline(fs,R, signals, &Qm,  &wm,  &Qf,  &wf,  &offline_on,  &larger,  &offtime,  &num_m,  &num_f) ;
    int offline_err = 0;
    offline(
        fs, 
        R_DELAY, 
        signals, 
        Qm, wm, Qf, wf,
        offline_err,
        larger,
        offtime,
        num_m,num_f
    );
    offline_num_ ++;
    trainedParameters_.SetQm(Qm) ;
    trainedParameters_.SetWm(wm) ;
    trainedParameters_.SetQf(Qf) ;
    trainedParameters_.SetWf(wf) ;
    trainedParameters_.SetNumF(num_f) ;
    trainedParameters_.SetNumM(num_m) ;
    if(offline_err||(Qm.array().isNaN().any())||(wm.array().isNaN().any())||(Qf.array().isNaN().any())||(wf.array().isNaN().any())||(!Qm.any())||(!Qf.any())||(!wm.any())||(!wf.any())){
        return -1 ;
    }
    return 0 ;
}

int EHGCoreHelper::Inference(const Eigen::MatrixXf &signals,EHGFeature &feature)
{
    int fs = EHGCoreConfig::GetInstance().GetSamlingFrequency() ;
    int mhr ;
    int fhr ;
    Eigen::MatrixXf Semf ;
    Eigen::MatrixXi RRm ;
    Eigen::MatrixXi RRf ;
    Eigen::MatrixXf Sem ;
    Eigen::MatrixXf Sef ;
    Eigen::MatrixXf Qm = trainedParameters_.GetQm() ;
    Eigen::MatrixXf wm  = trainedParameters_.GetWm() ;
    Eigen::MatrixXf Qf = trainedParameters_.GetQf() ;
    Eigen::MatrixXf Wf  = trainedParameters_.GetWf() ;
    std::vector<float> sp_m;  // 母亲信号片段（时间序列）
    std::vector<float> sp_f;
    float larger = 0;
    double ontime = 0;
    int Length = 0;
    int last_offline_on = offline_on ;
    int num_m = trainedParameters_.GetNumM() ;
    int num_f = trainedParameters_.GetNumF() ;
    online(fs, R_DELAY, signals, Qm, wm, Qf, Wf, Semf, Sem, Sef, qrsM, qrsf,offline_on,mhr,fhr,larger,ontime,num_m,num_f,RRm,RRf,ar_m,ar_f);
    online_num_ ++;
    if(last_offline_on != offline_on)
    {
        online_wrong_num_ ++;
    }else{
        Montage(feature,mhr1,fhr1);
#if 0
        std::string qrsM_all_path = "/home/gxh/workspace/EHGCore/data/qrsM_all.txt";
        EHGCoreHelper::file_output1(qrsM_all_path, qrsM_all, "\n");
        std::string qrsf_all_path = "/home/gxh/workspace/EHGCore/data/qrsf_all.txt";
        EHGCoreHelper::file_output1(qrsf_all_path, qrsf_all, "\n");
#endif
        feature.SetMotherHeartRate(mhr1);
        feature.SetFetalHeartRate(fhr1);
        Length = WINDOW_STEP * (online_wrong_num_ + 1);
        rebuild(sp_m,sp_f,Length,EXLen_m_,EXLen_f_,Next_EXlen_m_,Next_EXlen_f_);
        if(!sp_m.empty()){
            feature.SetMECG(sp_m);
        }
        if(!sp_f.empty()){
            feature.SetFECG(sp_f);
        }
#if 0
        if (accumulated_sp_m_.empty()) {
            accumulated_sp_m_ = sp_m;  // 首次拼接：直接赋值（等价�? "�?" 状态）
        } else { 
            accumulated_sp_m_.insert(
                accumulated_sp_m_.end(), 
                sp_m.begin(), 
                sp_m.end()
            );
        }                 
        if (accumulated_sp_f_.empty()) {
            accumulated_sp_f_ = sp_f;
        } else { 
            accumulated_sp_f_.insert(
                accumulated_sp_f_.end(), 
                sp_f.begin(), 
                sp_f.end()
            );
        }
#endif
        EXLen_m_ = Next_EXlen_m_;
        EXLen_f_ = Next_EXlen_f_;
        online_wrong_num_ = 0;      
#if 0
        // 保存母亲累积信号
        std::string sp_m_path = "/home/gxh/workspace/EHGCore/data/accumulated_sp_m.txt";
        file_output(sp_m_path, accumulated_sp_m_);  // 默认用空格分�?

        // 保存胎儿累积信号（每行一个元素）
        std::string sp_f_path = "/home/gxh/workspace/EHGCore/data/accumulated_sp_f.txt";
        file_output(sp_f_path, accumulated_sp_f_, "\n");  // 自定义分隔符为换�?
#endif
        if(qrsf_all.size() == 0 || qrsM_all.size() == 0){
        }else{
            warn_i++;
            if(warn_i > 10){
                warn_i = 0;
                std::vector<WaringFeature> warning_flags;
                int stop_time = 20000;
                Warn(M_max,M_min,f_max,f_min,stop_time,contraction_events,warning_flags);
                feature.SetWaning(warning_flags) ;
            }
        }
    }

    return offline_on ;
}

void EHGCoreHelper::Montage(EHGFeature &feature,float &mhr,float &fhr)
{
    int last_len = (offline_num_+online_num_-2)*config_.GetOnlineStep();
    mhr = 0,fhr = 0;
    int  data_step = WINDOW_STEP * (online_wrong_num_ + 1);
    if(new_size_m == 0){
        new_size_m = filterAndAppendQRS1(qrsM, qrsM_all, last_len, int(ECG_OUT / WINDOW_STEP),ECG_OUT + WINDOW_STEP + WINDOW_EX, new_size_m, 1);
    }else{
        new_size_m = filterAndAppendQRS1(qrsM, qrsM_all, last_len, online_wrong_num_,data_step + WINDOW_EX, new_size_m, 1);
    }
    if (new_size_f == 0) {
        new_size_f = filterAndAppendQRS1(qrsf, qrsf_all, last_len, int(ECG_OUT / WINDOW_STEP),ECG_OUT + WINDOW_STEP + WINDOW_EX, new_size_f, 0);
        new_size_f = filterAndAppendQRS1(qrsf, qrsf_all, last_len, int(ECG_OUT / WINDOW_STEP) - 1,ECG_OUT + WINDOW_STEP + WINDOW_EX, new_size_f, 0);
        new_size_f = filterAndAppendQRS1(qrsf, qrsf_all, last_len, int(ECG_OUT / WINDOW_STEP) - 2,ECG_OUT + WINDOW_STEP + WINDOW_EX, new_size_f, 0);
        complementRecentRRIntervals(qrsf_all, new_size_f, FETAL_IDEAL_INTERVAL,FETAL_MIN_INTERVAL, 0);
    } else{
        new_size_f = filterAndAppendQRS1(qrsf, qrsf_all, last_len, online_wrong_num_,data_step + WINDOW_EX, new_size_f, 0);
        new_size_f = filterAndAppendQRS1(qrsf, qrsf_all, last_len, online_wrong_num_ - 1,data_step + WINDOW_EX, new_size_f, 0);
        new_size_f = filterAndAppendQRS1(qrsf, qrsf_all, last_len, online_wrong_num_ - 2,data_step + WINDOW_EX, new_size_f, 0);
        complementRecentRRIntervals(qrsf_all, new_size_f + 2,FETAL_IDEAL_INTERVAL, FETAL_MIN_INTERVAL,0);
    }
    online_wrong_num_ = 0;
    if(qrsf_all.size() >= 15){
        ArrayXi last_13(13);
        int si = qrsf_all.size();
        for (int i=0;i<13;i++)
        {
            last_13(i) = qrsf_all(si-15+i,0);
        }
        ArrayXi deltas(12);
        for (int i = 0; i < 12; ++i) {
            deltas[i] = last_13[i + 1] - last_13[i];
        }
        int min_idx, max_idx;
        deltas.minCoeff(&min_idx);
        deltas.maxCoeff(&max_idx);
        VectorXi delta_vec = deltas.matrix().cast<int>();
        int idx_small = std::min(min_idx, max_idx);
        int idx_large = std::max(min_idx, max_idx);
        if (idx_small == idx_large){
            idx_small = (idx_small + 1) % 12;
        }
        Eigen::VectorXi new_delta_vec(delta_vec.size() - 2);
        int new_idx = 0;
        for (int i = 0; i < delta_vec.size(); ++i) {
            if (i != idx_large && i != idx_small) {
                new_delta_vec(new_idx++) = delta_vec(i);
            }
        }
        delta_vec = new_delta_vec;
        fhr = 200.0/(delta_vec.sum() / 10.0)*60.0;
    }
    if(qrsM_all.size() >= 15){
        ArrayXi last_13(13);
        int si = qrsM_all.size();
        for (int i=0;i<13;i++)
        {
            last_13(i) = qrsM_all(si-15+i,0);
        }
        ArrayXi deltas(12);
        for (int i = 0; i < 12; ++i) {
            deltas[i] = last_13[i + 1] - last_13[i];
        }
        int min_idx, max_idx;
        deltas.minCoeff(&min_idx);
        deltas.maxCoeff(&max_idx);
        VectorXi delta_vec = deltas.matrix().cast<int>();
        int idx_small = std::min(min_idx, max_idx);
        int idx_large = std::max(min_idx, max_idx);
        if (idx_small == idx_large){
            idx_small = (idx_small + 1) % 12;
        }
        Eigen::VectorXi new_delta_vec(delta_vec.size() - 2);
        int new_idx = 0;
        for (int i = 0; i < delta_vec.size(); ++i) {
            if (i != idx_large && i != idx_small) {
                new_delta_vec(new_idx++) = delta_vec(i);
            }
        }
        delta_vec = new_delta_vec;
        mhr = 200.0/(delta_vec.sum() / 10.0)*60.0;
    }
    //LOGGER_DEBUG("mhr:{}", mhr);
    //LOGGER_DEBUG("fhr:{}", fhr);
    // printf("mhr:%f\n",mhr);
    // printf("fhr:%f\n",fhr);
   
    //LOGGER_DEBUG("qrsM_all:{}", qrsM_all);
    //std::cout << "qrsM_all:\n" << qrsM_all << std::endl;
    //std::cout << "qrsf_all:\n" << qrsf_all << std::endl;
    // std::cout << "last_len:" << last_len << std::endl;
    qrsM.resize(0, 0);
    qrsf.resize(0, 0);
}

void EHGCoreHelper::rebuild(std::vector<float> &sp_m,std::vector<float> &sp_f,int Length,int EXLen_m,int EXLen_f,int &Next_EXlen_m,int &Next_EXlen_f)
{
    MatrixXf st_qrsf1 = buildStandardTemplate(ar_f, FS, 40.0f);
    MatrixXf st_qrsM1 = buildStandardTemplate(ar_m, FS, 40.0f);
    int kk = 0;
    int should_save1 = should_save_new_waveform(
        st_qrsf,
        st_qrsf1,
        config
    );
    int should_save2 = should_save_new_waveform(
        st_qrsM,
        st_qrsM1,
        config
    );
    if(should_save1){
        st_qrsf = st_qrsf1;
    }
    if(should_save2){
        st_qrsM = st_qrsM1;
    }
    LOGGER_DEBUG("st_qrsM.size():{}", st_qrsM.size());
    LOGGER_DEBUG("st_qrsf.size():{}", st_qrsf.size());
    MatrixXf last_x_rows_m,x_rows_m,last_x_rows_f,x_rows_f;
    MatrixXf sp_m_ = MatrixXf::Zero(Length, 1);
    MatrixXf sp_f_ = MatrixXf::Zero(Length, 1);
    int last_len = (offline_num_+online_num_-3)*config_.GetOnlineStep();
    int data_step = WINDOW_STEP * (online_wrong_num_ + 1);
    int low_ = last_len + ECG_OUT;
    int high_ = low_ + data_step;
    if(EXLen_m != 0){
        last_x_rows_m = st_qrsM.bottomRows(EXLen_m);
        sp_m_.middleRows(0,EXLen_m) = last_x_rows_m;
    }
    if(EXLen_f != 0){
        last_x_rows_f = st_qrsM.bottomRows(EXLen_f);
        sp_f_.middleRows(0,EXLen_f) = last_x_rows_f;
    }
    if(qrsM_all.size()<12){ 
        // LOGGER_DEBUG("qrsM_all.size():{}", qrsM_all.size());
        // LOGGER_DEBUG("st_qrsM:\n{}", st_qrsM);
        for(int i=0;i<qrsM_all.size();i++){
            if(i != 0 ){
                if(((qrsM_all(i,0)-qrsM_all(i-1,0))<MOTHER_MIN_INTERVAL) && kk == 1){
                    kk = 0;
                    continue;
                }
            }
            kk = 0;
            if((EXLen_m != 0) && (qrsM_all(i,0)-low_)<20){
                continue;
            }
            if(qrsM_all(i,0) >= low_ && qrsM_all(i,0) < high_){
                kk = 1;
                int lo = qrsM_all(i,0) - low_; 
                if((high_-qrsM_all(i,0))<40){
                    Next_EXlen_m = qrsM_all(i,0)+40-high_;
                    int ll = high_-qrsM_all(i,0);
                    x_rows_m = st_qrsM.middleRows(0,ll);
                    sp_m_.middleRows(lo,ll) = x_rows_m;
                }else{
                    sp_m_.middleRows(lo,40) = st_qrsM;
                }
            }
        }
    }
    else{
        int sz = qrsM_all.size();
        for(int i=0;i<12;i++){
            if((sz-i-1) != 0){
                if(((qrsM_all(sz-1-i,0)-qrsM_all(sz-2-i,0))<MOTHER_MIN_INTERVAL) && kk){
                    kk = 0;
                    continue;
                }
            }
            kk = 0;
            if((EXLen_m != 0) && (qrsM_all(sz-1-i,0)-low_)<20){
                continue;
            }
            if(qrsM_all(sz-1-i,0) >= low_ && qrsM_all(sz-1-i,0) < high_){
                kk = 1;
                int lo = qrsM_all(sz-1-i,0) - low_; 
                if((high_-qrsM_all(sz-1-i,0))<40){
                    Next_EXlen_m = qrsM_all(sz-1-i,0)+40-high_;
                    int ll = high_-qrsM_all(sz-1-i,0);
                    x_rows_m = st_qrsM.middleRows(0,ll);
                    sp_m_.middleRows(lo,ll) = x_rows_m;
                }else{
                    sp_m_.middleRows(lo,40) = st_qrsM;
                }
            }
        }
    }

    if(qrsf_all.size()<12)
    {
        for(int i=0;i<qrsf_all.size();i++){
            if(i != 0 ){
                if(((qrsf_all(i,0)-qrsf_all(i-1,0))<FETAL_MIN_INTERVAL) && kk == 1){
                    kk = 0;
                    continue;
                }
            }
            kk = 0;
            if((EXLen_f != 0) && (qrsf_all(i,0)-low_)<20){
                continue;
            }
            if(qrsf_all(i,0) >= low_ && qrsf_all(i,0) < high_){
                kk = 1;
                int lo = qrsf_all(i,0) - low_; 
                if((high_-qrsf_all(i,0))<40){
                    Next_EXlen_f = qrsf_all(i,0)+40-high_;
                    int ll = high_-qrsf_all(i,0);
                    x_rows_f = st_qrsM.middleRows(0,ll);
                    sp_f_.middleRows(lo,ll) = x_rows_f;
                }else{
                    sp_f_.middleRows(lo,40) = st_qrsM;
                }
            }
        }
    }else{
        int sz = qrsf_all.size();
        for(int i=0;i<12;i++){
            if((sz-i-1) != 0){
                if(((qrsf_all(sz-1-i,0)-qrsf_all(sz-2-i,0))<FETAL_MIN_INTERVAL) && kk == 1){
                    kk = 0;
                    continue;
                }
            }
            kk = 0;
            if((EXLen_f != 0) && (qrsf_all(sz-i-1,0)-low_)<20){
                continue;
            }
            if(qrsf_all(sz-1-i,0) >= low_ && qrsf_all(sz-1-i,0) < high_){
                kk = 1;
                int lo = qrsf_all(sz-1-i,0) - low_; 
                if((high_-qrsf_all(sz-1-i,0))<40){
                    Next_EXlen_f = qrsf_all(sz-1-i,0)+40-high_;
                    int ll = high_-qrsf_all(sz-1-i,0);
                    x_rows_f = st_qrsM.middleRows(0,ll);
                    sp_f_.middleRows(lo,ll) = x_rows_f;
                }else{
                    sp_f_.middleRows(lo,40) = st_qrsM;
                }
            }
        }
    }
    sp_m.assign(sp_m_.data(), sp_m_.data() + sp_m_.size());
    sp_f.assign(sp_f_.data(), sp_f_.data() + sp_f_.size());
    if(Next_EXlen_m > 40){
        Next_EXlen_m = 0;
    }
    if(Next_EXlen_f > 40){
        Next_EXlen_f = 0;
    }
}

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
    MatrixXf ehg_filt_final ;
    preprocessUC(signals.col(0),EHGCoreConfig::GetInstance().GetSamlingFrequency(), ehg_filt_final); 
    //std::cout<<ehg_filt_final.topRows(20)<<endl;
    MatrixXf RmsCurve ;
    extract_etoco(ehg_filt_final.col(0),EHGCoreConfig::GetInstance().GetSamlingFrequency(), RmsCurve);
    // std::cout << RmsCurve.row(0).head(10)<< std::endl;

   
    int step = EHGCoreConfig::GetInstance().GetETOCOOnlineStep();
    int total_cols = RmsCurve.cols();
    int strat_col = std::max(0,total_cols-step);
    int total_rows = ehg_filt_final.rows();
    int start_row = std::max(0, total_rows - step);
    int actual_len = total_rows - start_row;
    std::vector<float> etoco;
    etoco.reserve(step);
    for(int i = start_row; i < total_rows; i++) {
        etoco.push_back(RmsCurve(i,0));
    }

    feature.SetETOCOSignal(etoco);
    //====================
    //宫缩检测逻辑
    //====================
    float th = 0.000021654517f;//阈值，待手动输�?
    int fs = EHGCoreConfig::GetInstance().GetSamlingFrequency();
    static bool in_contraction = false;
    static int contraction_start = 0;   // 宫缩起点 (采样�?)
    static int contraction_end   = 0;   // 宫缩终点 (采样�?)
    static int count_con = 0;           // 宫缩次数
    static float strength_sum = 0.0f;   // 累计强度
    static int strength_samples = 0;    // 累计点数
    static int total_samples = 0;       // 全局计数器（时间戳用�?
    
    total_samples += step;

    if(etoco[0]>=th)
    {
        if(!in_contraction)
        {
            //宫缩开�?
            in_contraction = true;
            contraction_start = total_samples;
            strength_sum = 0.0f;
            strength_samples =0;
        }
        contraction_end = total_samples;
        strength_sum+=etoco[0];
        strength_samples++;
    }
    else
    {
        // static std::ofstream ofs("contraction_log.txt", std::ios::app); // 追加模式
        if(in_contraction)
        {
            //宫缩结束
            int duration_samples = contraction_end - contraction_start;
            double duration_s = (double)duration_samples / fs;
            if (duration_s >= 30.0) { // 超过30s才算一次宫�?
                ++count_con;
                // cout<<"abcdefg"<<contraction_start<<"---"<<contraction_end<<endl;
                float avg_strength = strength_sum / strength_samples;
                // ofs << "宫缩 #" << count_con 
                //     << " 开�?:" << contraction_start
                //     << " 结束:" << contraction_end
                //     << " 持续(s):" << duration_s
                //     << " 平均强度:" << avg_strength
                //     << std::endl;
                // ofs.flush();
            }
        in_contraction=false;
        }
    }
    
    static int strength_time =0;
    static float strength =0.0f;
    strength_time=strength_time+step;
    // std::cout<<strength_time<<endl;
    if(strength_time<10*(EHGCoreConfig::GetInstance().GetSamlingFrequency()))
    {
        strength+=etoco[0];
    }
    else
    {
        strength=(0 == strength_time) ? 0:strength/((float)strength_time/step) ;//�?10秒更新宫缩强�?
        feature.SetETOCOStrength(strength) ;
        
        // std::cout<<strength<<endl;
        //保存�?
        strength = 0.0f;
        strength_time = 0;
    }
    
    // 滤波后的数据输出
    

    std::vector<float> filt_signal;
    filt_signal.reserve(actual_len);
    for (int i = start_row; i < total_rows; i++) {
        filt_signal.push_back(ehg_filt_final(i, 0));  // 列向量取�?
    }
    // LOGGER_DEBUG("filt_signal size: {}",filt_signal.size()) ;
    feature.SetEHGSignal(filt_signal) ;
    // std::cout << "ehg_filt_final: " << ehg_filt_final.rows() << " x " << ehg_filt_final.cols() << std::endl;
    // // std::cout << "filt_signal size: " << filt_signal.size() << std::endl;
    // // std::cout << "start_row: " << start_row << " total_rows: " << total_rows << std::endl;
    // feature.SetFilteredSignal(filt_signal); 

    //
    // static std::ofstream ofs("etoco_output.txt", std::ios::app); // 追加模式
    // for (float v : etoco) {
    //     ofs << v << "\n";   // 每个值单独一�?
    // }
    // ofs.flush();
    // char cwd[PATH_MAX];
    // if (getcwd(cwd, sizeof(cwd)) != nullptr) {
    //     std::cout << "Current working dir: " << cwd << std::endl;
    // }
    return 0 ;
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
	return true ;
}

}


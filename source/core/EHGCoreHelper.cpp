#include "core/EHGCoreHelper.h"
#include "EHGCore.h"
#include "common/logger.h"
#include "offline.h"

#ifdef __linux__
#include <unistd.h>
#endif
#include "core/config/EHGCoreConfig.h"
#include "online.h"
#include "PostProcessing.h"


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
    int offline_on = 0 ;
    float larger = 0;
    double ontime = 0;
    int num_m = trainedParameters_.GetNumM() ;
    int num_f = trainedParameters_.GetNumF() ;
    online(fs, R_DELAY, signals, Qm, wm, Qf, Wf, Semf, Sem, Sef, qrsM, qrsf,offline_on,mhr,fhr,larger,ontime,num_m,num_f,RRm,RRf,ar_m,ar_f);
    online_num_ ++;
    if(offline_on > 0)
    {
        online_wrong_num_ ++;
    }
    feature.SetMotherHeartRate(mhr) ;
    feature.SetFetalHeartRate(fhr) ;

    return offline_on ;
}

void EHGCoreHelper::Montage(EHGFeature &feature,float &mhr,float &fhr)
{
    int last_len = (offline_num_+online_num_)*config_.GetOnlineStep();
    mhr = 0,fhr = 0;
    int  data_step = WINDOW_STEP * (online_wrong_num_ + 1);
    if(new_size_m == 0){
        new_size_m = filterAndAppendQRS(qrsM, qrsM_all, last_len, int(ECG_OUT / WINDOW_STEP),ECG_OUT + WINDOW_STEP + WINDOW_EX, new_size_m, 1);
    }else{
        new_size_m = filterAndAppendQRS(qrsM, qrsM_all, last_len, online_wrong_num_,data_step + WINDOW_EX, new_size_m, 1);
    }
    if (new_size_f == 0) {
        new_size_f = filterAndAppendQRS(qrsf, qrsf_all, last_len, int(ECG_OUT / WINDOW_STEP),ECG_OUT + WINDOW_STEP + WINDOW_EX, new_size_f, 0);
        new_size_f = filterAndAppendQRS(qrsf, qrsf_all, last_len, int(ECG_OUT / WINDOW_STEP) - 1,ECG_OUT + WINDOW_STEP + WINDOW_EX, new_size_f, 0);
        complementRecentRRIntervals(qrsf_all, new_size_f, FETAL_IDEAL_INTERVAL,FETAL_MIN_INTERVAL, 0);
    } else{
        new_size_f = filterAndAppendQRS(qrsf, qrsf_all, last_len, online_wrong_num_,data_step + WINDOW_EX, new_size_f, 0);
        new_size_f = filterAndAppendQRS(qrsf, qrsf_all, last_len, online_wrong_num_ - 1,data_step + WINDOW_EX, new_size_f, 0);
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
    printf("mhr:%f\n",mhr);
    printf("fhr:%f\n",fhr);
    //std::cout << "qrsM_all:\n" << qrsM_all << std::endl;
    //std::cout << "qrsf_all:\n" << qrsf_all << std::endl;
    qrsM.resize(0, 0);
    qrsf.resize(0, 0);
}

// void rebuild(std::vector<float> &sp_m,std::vector<float> &sp_f,std::vector<int> &lo_m,std::vector<int> &lo_f)
// {

// }
}
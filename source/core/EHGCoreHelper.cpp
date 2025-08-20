#include "core/EHGCoreHelper.h"
#include "EHGCore.h"
#include "common/logger.h"
#include "offline.h"

#ifdef __linux__
#include <unistd.h>
#endif
#include "core/config/EHGCoreConfig.h"
#include "online.h"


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
    Eigen::MatrixXi qrsM,qrsf;
    int offline_on = 0 ;
    float larger = 0;
    double ontime = 0;
    int num_m = trainedParameters_.GetNumM() ;
    int num_f = trainedParameters_.GetNumF() ;
    MatrixXf ar_m,ar_f;
    online(fs, R_DELAY, signals, Qm, wm, Qf, Wf, Semf, Sem, Sef, qrsM, qrsf,offline_on,mhr,fhr,larger,ontime,num_m,num_f,RRm,RRf,ar_m,ar_f);

    feature.SetMotherHeartRate(mhr) ;
    feature.SetFetalHeartRate(fhr) ;
    return offline_on ;
}

}
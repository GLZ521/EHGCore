#ifndef EHGCOREHELPER_H
#define EHGCOREHELPER_H

#include <Eigen/Dense>
#include "core/config/EHGCoreConfig.h"
#include "EHGFeature.h"
#include "model/TrainedParametersModel.h"
#pragma once

namespace FlexMatrix::Earth::Core{

class EHGCoreHelper
{
public:
    
    ~EHGCoreHelper() = default;

    static EHGCoreHelper &GetInstance() ;

    int Training(const Eigen::MatrixXf &signals)  ;
    int Inference(const Eigen::MatrixXf &signals,EHGFeature &feature) ;
    void Montage(EHGFeature &feature,float &mhr,float &fhr);
    void rebuild(std::vector<float> &sp_m,std::vector<float> &sp_f,int Length,int EXLen_m,int EXLen_f,int &Next_EXlen_m,int &Next_EXlen_f);
    int Warn(const float &M_max,const float &M_min,const float &f_max,const float &f_min,int &stop_time,Eigen::MatrixXd& contraction_events,std::vector<int> &warning_flags);
private:
    EHGCoreHelper();
private:
   
    EHGCoreConfig &config_ = EHGCoreConfig::GetInstance() ;


    TrainedParametersModel trainedParameters_ ;
    int offline_num_ = 0;
    int online_num_ = 0;
    int online_wrong_num_ = 0;
    int new_size_m = 0,new_size_f = 0;
    int offline_on = 0 ;
    float mhr1 = 0,fhr1 = 0;
    int EXLen_m_ = 0,EXLen_f_ = 0;
    int Next_EXlen_m_ = 0,Next_EXlen_f_ = 0;
    std::vector<float> sp_m,sp_f;
    Eigen::MatrixXi qrsM_all,qrsf_all,qrsM,qrsf;
    Eigen::MatrixXf ar_m,ar_f;
};

}

#endif
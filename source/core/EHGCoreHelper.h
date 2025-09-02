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
private:
    EHGCoreHelper();
private:
   
    EHGCoreConfig &config_ = EHGCoreConfig::GetInstance() ;


    TrainedParametersModel trainedParameters_ ;
    int offline_num_ = 0;
    int online_num_ = 0;
    int online_wrong_num_ = 0;
    int new_size_m = 0,new_size_f = 0;
    Eigen::MatrixXi qrsM_all,qrsf_all,qrsM,qrsf;
    Eigen::MatrixXf ar_m,ar_f;
};

}

#endif
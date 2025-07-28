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
private:
    EHGCoreHelper();
private:
   
    EHGCoreConfig &config_ = EHGCoreConfig::GetInstance() ;


    TrainedParametersModel trainedParameters_ ;
};

}

#endif
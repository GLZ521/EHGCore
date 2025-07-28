#include "EHGCoreConfig.h"
#include <stdexcept>


DEFAULT_NAMESPACE_BEGIN

EHGCoreConfig::EHGCoreConfig()
{
    samlingFrequency_ = 200 ;
    onlineAnalysisSingleChannelSignalWindowsSize_ = 1000 ;
    onlineAnalysisSingleChannelSignalStepSize_ = 50 ;
    offlineAnalysisSingleChannelSignalWindowsSize_ = 3000 ;
    offlineAnalysisSingleChannelSignalStepSize_ = 120000 ;
    channelNumber_ = 16 ;
    rDelay_ = 1 ;
    po_ = 0.0 ;
    referNumber_ = 4 ;
    motherThre_ = 3 ;
    fetalThre_ = 4 ;
}

EHGCoreConfig &EHGCoreConfig::GetInstance()
{
    static EHGCoreConfig instance;
    return instance;
}

void EHGCoreConfig::Init(int fs,int channelNumber)
{   
    samlingFrequency_ = fs ;
    channelNumber_ = channelNumber ;
    isInit_ = true ;
}


void EHGCoreConfig::CheckIsInit()  
{
    if(!isInit_)
    {
        throw std::runtime_error("EHGCoreConfig is not initialized. Please call Init() before using it.");
    }
}

DEFAULT_NAMESPACE_END
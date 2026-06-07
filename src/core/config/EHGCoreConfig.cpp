#include "EHGCoreConfig.h"
#include <stdexcept>
#include <cmath>


DEFAULT_NAMESPACE_BEGIN

EHGCoreConfig::EHGCoreConfig()
{
    samlingFrequency_ = 250 ;
    onlineAnalysisSingleChannelSignalWindowsSize_ = samlingFrequency_ * 30 ;
    onlineAnalysisSingleChannelSignalStepSize_ = samlingFrequency_ * 5 ;
    offlineAnalysisSingleChannelSignalWindowsSize_ = samlingFrequency_ * 30 ;
    offlineAnalysisSingleChannelSignalStepSize_ = samlingFrequency_ * 5 ;
    channelNumber_ = 16 ;
    rDelay_ = 1 ;
    po_ = 0.0 ;
    referNumber_ = 4 ;
    motherThre_ = 15 ;
    fetalThre_ = 20 ;

    eTOTOWindowsSize_ = 6000 ;
    eTOCOSingleChannelSignalStepSize_ = 50 ;

    fetalMovementWindowsSize_ = 25 ;
    fetalMovementSingleChannelSignalStepSize_ = 5 ;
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

    // 使离线窗长/步长样本数与 (秒配置 + 当前采样率) 保持一致
    offlineAnalysisSingleChannelSignalWindowsSize_ =
        static_cast<int>(std::round(offlineSlidingWinSec_ * samlingFrequency_));
    offlineAnalysisSingleChannelSignalStepSize_ =
        static_cast<int>(std::round(offlineSlidingStepSec_ * samlingFrequency_));

    // 保持在线参数与历史默认行为一致 (45s/15s)
    onlineAnalysisSingleChannelSignalWindowsSize_ = samlingFrequency_ * 30;
    onlineAnalysisSingleChannelSignalStepSize_ = samlingFrequency_ * 5;
    
    isInit_ = true ;
}


void EHGCoreConfig::CheckIsInit()  
{
    // if(!isInit_)
    // {
    //     throw std::runtime_error("EHGCoreConfig is not initialized. Please call Init() before using it.");
    // }
}

DEFAULT_NAMESPACE_END
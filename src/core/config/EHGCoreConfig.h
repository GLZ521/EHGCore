#ifndef EHGCORECONFIG_H
#define EHGCORECONFIG_H

#pragma once
#include "core/common/constant.h"
#include <cmath>

DEFAULT_NAMESPACE_BEGIN

class EHGCoreConfig
{
public:
    ~EHGCoreConfig() = default;
    static EHGCoreConfig &GetInstance();

    void Init(int fs,int channelNumber) ;

    void CheckIsInit()   ;

    int GetChannelNumber() const
    {
        return channelNumber_ ;
    }
    
    int GetOfflineAnalysisSingleChannelSignalWindowsSize() const
    {
        return offlineAnalysisSingleChannelSignalWindowsSize_ ;
    }

    int GetOfflineAnalysisSingleChannelSignalStepSize() const
    {
        return offlineAnalysisSingleChannelSignalStepSize_ ;
    }

    int GetOnlineAnalysisSingleChannelSignalWindowsSize() const
    {
        return onlineAnalysisSingleChannelSignalWindowsSize_ ;
    }

    int GetSamlingFrequency() const
    {
        return samlingFrequency_ ;
    }

    int GetRDelay() const
    {
        return rDelay_ ;
    }

    int GetOnlineStep(){
        return onlineAnalysisSingleChannelSignalStepSize_ ;
    }
    double GetPo(){
        return po_ ;
    }

    int GetReferNumber(){
        return referNumber_ ;
    }
    int GetMotherThre(){
        return motherThre_ ;
    } ;
    int GetFetalThre(){
        return fetalThre_ ;
    } ;

    int GetETOCOWindowsSize(){
        return eTOTOWindowsSize_ ;
    } ;
    int GetETOCOOnlineStep(){
        return eTOCOSingleChannelSignalStepSize_ ;
    } ;

    int GetFetalMovementWindowsSize(){
        return fetalMovementWindowsSize_ ;
    } ;
    int GetFetalMovementOnlineStepSize(){
        return fetalMovementSingleChannelSignalStepSize_ ;
    } ;

    // -------- offline-sliding 调度参数 --------
    double GetOfflineSlidingWinSec() const { return offlineSlidingWinSec_; }
    double GetOfflineSlidingStepSec() const { return offlineSlidingStepSec_; }
    int GetPartBInterval() const { return partBInterval_; }

    void SetOfflineSlidingWinSec(double v)
    {
        offlineSlidingWinSec_ = v;
        if (samlingFrequency_ > 0) {
            offlineAnalysisSingleChannelSignalWindowsSize_ =
                static_cast<int>(std::round(offlineSlidingWinSec_ * samlingFrequency_));
        }
    }

    void SetOfflineSlidingStepSec(double v)
    {
        offlineSlidingStepSec_ = v;
        if (samlingFrequency_ > 0) {
            offlineAnalysisSingleChannelSignalStepSize_ =
                static_cast<int>(std::round(offlineSlidingStepSec_ * samlingFrequency_));
        }
    }
    void SetPartBInterval(int v)            { partBInterval_ = v; }
private:
    EHGCoreConfig() ;
private:
    int samlingFrequency_ ;
    int channelNumber_ ;
    int onlineAnalysisSingleChannelSignalWindowsSize_ ;
    int onlineAnalysisSingleChannelSignalStepSize_ ;
    int offlineAnalysisSingleChannelSignalWindowsSize_ ;
    int offlineAnalysisSingleChannelSignalStepSize_ ;
    int rDelay_ ;
    double po_ ;
    int referNumber_ ;
    bool isInit_{false} ;
    int motherThre_ ;
    int fetalThre_ ;

    int eTOTOWindowsSize_ ;
    int eTOCOSingleChannelSignalStepSize_ ;
    
    int fetalMovementWindowsSize_ ; 
    int fetalMovementSingleChannelSignalStepSize_ ;

    // offline-sliding 调度参数
    double offlineSlidingWinSec_{30.0};    ///< 滑窗窗长 (秒)
    double offlineSlidingStepSec_{5.0};   ///< 滑窗步长 (秒)
    int partBInterval_{4};                 ///< 每隔几窗运行一次 Part B
};

DEFAULT_NAMESPACE_END

#endif
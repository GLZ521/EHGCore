#ifndef EHGCORECONFIG_H
#define EHGCORECONFIG_H

#pragma once
#include "core/common/constant.h"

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
};

DEFAULT_NAMESPACE_END

#endif
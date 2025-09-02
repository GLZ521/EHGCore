#include "EHGCore.h"
#include "core/EHGCoreHelper.h"
#include "core/config/EHGCoreConfig.h"
#include "EHGCoreHelper.h"
#include "core/model/signal/fifo/SignalBufferModel.h"
#include <atomic>
#include <thread>
#ifdef __linux__
#include <unistd.h>
#endif
#include "core/common/logger.h"


namespace FlexMatrix::Earth::Core{

EHGCore::EHGCore() 
{
    currentState_ = ProcessState::GATHER_DATA ;
    // isTrainingSuccess_ = false ;
}

EHGCore &EHGCore::GetInstance() {
    static EHGCore instance;
    return instance;
}

std::atomic<bool> isRunningOfflineWorkder{false} ;
void OfflineTrainingWorkder(Eigen::MatrixXf &signal){
    isRunningOfflineWorkder.store(true) ;
    // offline 
    
    isRunningOfflineWorkder.store(false) ;
}

size_t EHGCore::AddSignal(const std::vector<ChannelFrame> &matrix)
{
    SignalBufferModel::GetInstance().AddSignal(matrix) ; 
    return SignalBufferModel::GetInstance().GetBufferSize()  ;
}


int EHGCore::Training()
{
    Eigen::MatrixXf signal = SignalBufferModel::GetInstance().GetBufferedDataIfReady() ;   
    return EHGCoreHelper::GetInstance().Training(signal) ;
}


int EHGCore::Inference(EHGFeature &feature)
{
    Eigen::MatrixXf signal = SignalBufferModel::GetInstance().GetBufferedDataIfReady() ;
    return EHGCoreHelper::GetInstance().Inference(signal,feature) ;
}

void EHGCore::Montage(EHGFeature &feature,float &mhr,float &fhr)
{
    return EHGCoreHelper::GetInstance().Montage(feature,mhr,fhr) ;
}

bool EHGCore::IsCanTraining() 
{
    auto bufferSize = SignalBufferModel::GetInstance().GetBufferSize() ;
    return bufferSize >= EHGCoreConfig::GetInstance().GetOfflineAnalysisSingleChannelSignalWindowsSize() ;
}

bool EHGCore::IsCanInference() 
{
    auto bufferSize = SignalBufferModel::GetInstance().GetBufferSize() ;
    return bufferSize >= EHGCoreConfig::GetInstance().GetOnlineAnalysisSingleChannelSignalWindowsSize() ;
}

void EHGCore::Init(int fs, int channelNumber) 
{
    EHGCoreConfig &config = EHGCoreConfig::GetInstance();
    config.Init(fs,channelNumber) ;
    InitSpdlog() ;
}

void EHGCore::ResetFifo()
{
    Eigen::MatrixXf signal = SignalBufferModel::GetInstance().GetBufferedDataIfReady() ;  
}

}
#include "EHGCore.h"
#include "core/EHGCoreHelper.h"
#include "core/config/EHGCoreConfig.h"
#include "EHGCoreHelper.h"
#include "core/model/signal/fifo/SignalBufferModel.h"
#include <atomic>
#include <thread>
#include <vector>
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
    SignalBufferModel::GetInstance().AddSignal(matrix) ; //胎心，
    SignalBufferModel::GetInstance().AddETOCOSignal(matrix) ;  // 提取etoco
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

void EHGCore::rebuild(std::vector<float> &sp_m,std::vector<float> &sp_f,int Length,int EXLen_m,int EXLen_f,int &Next_EXlen_m,int &Next_EXlen_f)
{
    return EHGCoreHelper::GetInstance().rebuild(sp_m,sp_f,Length,EXLen_m,EXLen_f,Next_EXlen_m,Next_EXlen_f);
}

// int EHGCore::Warn(const float &M_max,const float &M_min,const float &f_max,const float &f_min,int &stop_time,std::vector<int> &warning_flags)
// {
//     Eigen::MatrixXd contraction_events;//This matrix records the contraction information, which needs to be obtained from other sources later.
//     return EHGCoreHelper::GetInstance().Warn(M_max,M_min,f_max,f_min,stop_time,contraction_events);
// }

int EHGCore::score(std::vector<double> &index_vetor1,int mod)
{
    Eigen::MatrixXd contraction_events,fmove_events;
    return EHGCoreHelper::GetInstance().score(index_vetor1,mod,fmove_events,contraction_events);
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

bool EHGCore::IsCanGetETOCO()
{
    auto bufferSize = SignalBufferModel::GetInstance().GetETOCOBufferSize() ;
    return bufferSize >= EHGCoreConfig::GetInstance().GetETOCOWindowsSize() ;
}

void EHGCore::Init(int fs, int channelNumber,const std::string &logLevel,const std::string &logPath) 
{
    EHGCoreConfig &config = EHGCoreConfig::GetInstance();
    config.Init(fs,channelNumber) ;
    // InitSpdlog(logLevel,logPath) ;
}

void EHGCore::ResetFifo()
{
    Eigen::MatrixXf signal = SignalBufferModel::GetInstance().GetBufferedDataIfReady() ;  
}

void EHGCore::ResetETOCOFifo() 
{
    Eigen::MatrixXf signal = SignalBufferModel::GetInstance().GetETOCOBufferedDataIfReady() ;  
}

int EHGCore::GetETOCO(EHGFeature &feature) 
{
    Eigen::MatrixXf signal = SignalBufferModel::GetInstance().GetETOCOBufferedDataIfReady() ;  
    return EHGCoreHelper::GetInstance().GetETOCO(signal,feature) ;
}

void EHGCore::AddIMUSignal(const float ax, const float ay, const float az,
                      const float gx, const float gy, const float gz)
{
    SignalBufferModel::GetInstance().AddIMUSignal(ax,ay,az,gx,gy,gz) ;
}

bool EHGCore::IsCanFetalMovementDetect() 
{
    auto bufferSize = SignalBufferModel::GetInstance().GetIMUBufferSize() ;
    return bufferSize >= EHGCoreConfig::GetInstance().GetFetalMovementWindowsSize() ;
}

bool EHGCore::DetectFetalMovementDetect() 
{
    std::vector<double> ax,ay,az,gx,gy,gz ;
    int step = EHGCoreConfig::GetInstance().GetFetalMovementOnlineStepSize() ;
    SignalBufferModel::GetInstance().GetIMUSignal(step,ax,ay,az,gx,gy,gz) ;
    int fetalMovementResult = EHGCoreHelper::GetInstance().DetectFetalMovementDetect(ax,ay,az,gx,gy,gz) ;
    return fetalMovementResult > 0 ;
    // return 0 ;
}

void EHGCore::ResetFetalMovementFifo() 
{
    std::vector<double> ax,ay,az,gx,gy,gz ;
    int step = EHGCoreConfig::GetInstance().GetFetalMovementOnlineStepSize() ;
    SignalBufferModel::GetInstance().GetIMUSignal(step,ax,ay,az,gx,gy,gz) ;
}

}
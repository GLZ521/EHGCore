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
    // currentState_ = ProcessState::GATHER_DATA ;
    // isTrainingSuccess_ = false ;
}

EHGCore &EHGCore::GetInstance() {
    static EHGCore instance;
    return instance;
}


size_t EHGCore::AddSignal(const std::vector<ChannelFrame> &matrix)
{
    SignalBufferModel::GetInstance().AddSignal(matrix) ; //胎心，
    return SignalBufferModel::GetInstance().GetBufferSize()  ;
}

size_t EHGCore::AddETOCOSignal(const std::vector<ChannelFrame> &matrix)
{
    SignalBufferModel::GetInstance().AddETOCOSignal(matrix) ;  // 提取etoco
    return SignalBufferModel::GetInstance().GetBufferSize()  ;
}


State EHGCore::Training()
{
    int fs = EHGCoreConfig::GetInstance().GetSamlingFrequency();
    Eigen::MatrixXf signal_f = SignalBufferModel::GetInstance().GetBufferedDataIfReady();
    Eigen::MatrixXd signal = signal_f.cast<double>();
    int result = EHGCoreHelper::GetInstance().Training(signal, fs);
    if (0 == result) 
    {
        return State::Success;
    }
    if (-2 == result) 
    {
        return State::Success;
    }
    return State::Success;
}


State EHGCore::Inference(EHGFeature &feature)
{
    int fs = EHGCoreConfig::GetInstance().GetSamlingFrequency();
    Eigen::MatrixXf signal_f = SignalBufferModel::GetInstance().GetBufferedDataIfReady();
    Eigen::MatrixXd signal = signal_f.cast<double>();
    int result = EHGCoreHelper::GetInstance().Inference(signal, feature);
    if (0 == result || 1 == result) 
    {
        return State::Success;
    }
    if (-2 == result) 
    {
        return State::InvalidData;
    }
    return State::Failed;
}

void EHGCore::Montage(EHGFeature &feature,float &mhr,float &fhr)
{
    // return EHGCoreHelper::GetInstance().Montage(feature,mhr,fhr) ;
}

void EHGCore::rebuild(std::vector<float> &sp_m,std::vector<float> &sp_f,int Length,int EXLen_m,int EXLen_f,int &Next_EXlen_m,int &Next_EXlen_f)
{
    // return EHGCoreHelper::GetInstance().rebuild(sp_m,sp_f,Length,EXLen_m,EXLen_f,Next_EXlen_m,Next_EXlen_f);
}

// int EHGCore::Warn(const float &M_max,const float &M_min,const float &f_max,const float &f_min,int &stop_time,std::vector<int> &warning_flags)
// {
//     Eigen::MatrixXd contraction_events;//This matrix records the contraction information, which needs to be obtained from other sources later.
//     return EHGCoreHelper::GetInstance().Warn(M_max,M_min,f_max,f_min,stop_time,contraction_events);
// }

int EHGCore::score(std::vector<double> &index_vetor1,int mod,std::vector<double> fmove_events_1,std::vector<double> fmove_events_2,std::vector<double> contraction_events_1,std::vector<double> contraction_events_2,EHGFeature &feature,std::vector<int> &qrsf_all_)
{
    // return EHGCoreHelper::GetInstance().score(index_vetor1,mod,fmove_events_1,fmove_events_2,contraction_events_1,contraction_events_2,feature,qrsf_all_);
    return -1 ;
}

bool EHGCore::IsCanTraining() 
{
    auto bufferSize = SignalBufferModel::GetInstance().GetBufferSize() ;
    // LOGGER_DEBUG("bufferSize: {}",bufferSize) ;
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
    // LOGGER_DEBUG("buffer size: {} windows: {}", bufferSize,  EHGCoreConfig::GetInstance().GetETOCOWindowsSize()) ;
    return bufferSize >= EHGCoreConfig::GetInstance().GetETOCOWindowsSize() ;
}

void EHGCore::Init(int fs, int channelNumber,const std::string &logLevel,const std::string &logPath) 
{
    EHGCoreConfig &config = EHGCoreConfig::GetInstance();
    // config.Init(fs,channelNumber) ;
    // EHGCoreHelper::GetInstance().Precompute();
    // printf("--- HELP I AM PRECOMPUTING ---\n");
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

void EHGCore::SetMotherHRTSafeRange(const float &lower,const float &upper) 
{
    EHGCoreHelper::GetInstance().SetMotherHRTSafeRange(lower, upper) ;
}

void EHGCore::SetFetalHRTSafeRange(const float &lower,const float &upper) 
{
    EHGCoreHelper::GetInstance().SetFetalHRTSafeRange(lower, upper) ;
}

bool EHGCore::SetRuntimeFolder(const std::string &runtimeFolder) 
{
    return EHGCoreHelper::GetInstance().SetRuntimeFolder(runtimeFolder) ;
}

void EHGCore::Reset() 
{
    SignalBufferModel::GetInstance().Reset() ;
    EHGCoreHelper::GetInstance().reset_for_next_test() ;
}

}
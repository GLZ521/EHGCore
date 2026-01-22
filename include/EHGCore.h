 /// @file EHGCore.h
 /// @brief EHGCore 
 /// @createtime 2025-05-20

#ifndef EHGCORE_H
#define EHGCORE_H

#include "ChannelFrame.h"
#include <vector>
// #include "./BlockingQueue.h"
#include "EHGFeature.h"
#include <cstddef>
#include "TemplateEnumConstant.h"

namespace FlexMatrix::Earth::Core{

#define RESULT_ENUM_ITEMS(X) \
X(State,Success)  \
X(State,Failed)  \
X(State,InvalidData)  \

DEFINE_ENUM_WITH_STRINGS(State, RESULT_ENUM_ITEMS) ;

class EHGCore{
public:
    static EHGCore &GetInstance() ;

    size_t AddSignal(const std::vector<ChannelFrame> &matrix) ;
    size_t AddETOCOSignal(const std::vector<ChannelFrame> &matrix) ;
    void AddIMUSignal(const float ax, const float ay, const float az,
                      const float gx, const float gy, const float gz) ;
    // ProcessState ProcessECG(const std::vector<ChannelFrame> &matrix) ;
    void Init(int fs, int channelNumber,const std::string &logLevel="debug",const std::string &logPath="") ;

    State Training() ;
    State Inference(EHGFeature &feature) ;
    void Montage(EHGFeature &feature,float &mhr,float &fhr);
    void rebuild(std::vector<float> &sp_m,std::vector<float> &sp_f,int Length,int EXLen_m,int EXLen_f,int &Next_EXlen_m,int &Next_EXlen_f);
    // int Warn(const float &M_max,const float &M_min,const float &f_max,const float &f_min,int &stop_time,std::vector<int> &warning_flags);
    int score(std::vector<double> &index_vetor1,int mod,std::vector<double> fmove_events_1,std::vector<double> fmove_events_2,std::vector<double> contraction_events_1,std::vector<double> contraction_events_2,EHGFeature &feature,std::vector<int> &qrsf_all_);

    int GetETOCO(EHGFeature &feature) ;

    bool IsCanTraining() ;
    bool IsCanInference() ;
    void ResetFifo() ;

    bool IsCanGetETOCO() ;
    void ResetETOCOFifo() ;

    bool IsCanFetalMovementDetect() ;
    bool DetectFetalMovementDetect() ;
    void ResetFetalMovementFifo() ;

    void SetMotherHRTSafeRange(const float &lower,const float &upper) ;
    void SetFetalHRTSafeRange(const float &lower,const float &upper) ;
    bool SetRuntimeFolder(const std::string &runtimeFolder) ;
    void Reset() ;
private:
    EHGCore()  ;
    
private:
    // ProcessState currentState_ ;
    // bool isTrainingSuccess_ ;
    // int motherChannelNo_{-1} ;
    // int fetalChannelNo_ {-1} ;
} ;

} ;

#endif
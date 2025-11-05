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
namespace FlexMatrix::Earth::Core{

enum class ProcessState {
    GATHER_DATA,
    PROCESS_TRAINING,
    PROCESS_TRAINING_FINISHED,
    PROCESS_INFERRING,
    PROCESS_INFERRING_FINISHED
};

class EHGCore{
public:
    static EHGCore &GetInstance() ;

    size_t AddSignal(const std::vector<ChannelFrame> &matrix) ;
    void AddIMUSignal(const float ax, const float ay, const float az,
                      const float gx, const float gy, const float gz) ;
    // ProcessState ProcessECG(const std::vector<ChannelFrame> &matrix) ;
    void Init(int fs, int channelNumber,const std::string &logLevel="debug",const std::string &logPath="") ;

    int Training() ;
    int Inference(EHGFeature &feature) ;
    void Montage(EHGFeature &feature,float &mhr,float &fhr);
    void rebuild(std::vector<float> &sp_m,std::vector<float> &sp_f,int Length,int EXLen_m,int EXLen_f,int &Next_EXlen_m,int &Next_EXlen_f);
    // int Warn(const float &M_max,const float &M_min,const float &f_max,const float &f_min,int &stop_time,std::vector<int> &warning_flags);
    int score(std::vector<double> &index_vetor1,int mod);

    int GetETOCO(EHGFeature &feature) ;

    bool IsCanTraining() ;
    bool IsCanInference() ;
    void ResetFifo() ;

    bool IsCanGetETOCO() ;
    void ResetETOCOFifo() ;

    bool IsCanFetalMovementDetect() ;
    bool DetectFetalMovementDetect() ;
    void ResetFetalMovementFifo() ;

    // ProcessState GetProcessState() ;

    // void SetMotherChannelNo(int motherChannel){
    //     this->motherChannelNo_ = motherChannel ;
    // }

    // void SetFetalChannelNo(int fetalChannelNo){
    //     this->fetalChannelNo_ = fetalChannelNo ;
    // }

    // int GetMotherChannelNo(){
    //     return motherChannelNo_ ;
    // }
    // int GetFetalChannelNo(){
    //     return fetalChannelNo_ ;
    // }
private:
    EHGCore()  ;
    
private:
    ProcessState currentState_ ;
    // bool isTrainingSuccess_ ;
    // int motherChannelNo_{-1} ;
    // int fetalChannelNo_ {-1} ;
} ;

} ;

#endif
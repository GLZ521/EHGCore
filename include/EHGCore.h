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
    // ProcessState ProcessECG(const std::vector<ChannelFrame> &matrix) ;
    void Init(int fs, int channelNumber) ;

    int Training() ;
    int Inference(EHGFeature &feature) ;
    void Montage(EHGFeature &feature,float &mhr,float &fhr);

    bool IsCanTraining() ;
    bool IsCanInference() ;
    void ResetFifo() ;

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
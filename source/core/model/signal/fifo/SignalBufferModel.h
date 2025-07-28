#ifndef SIGNALBUFFERMODEL_H
#define SIGNALBUFFERMODEL_H

#include <Eigen/Dense>
#include "ChannelFrame.h"
#pragma once
namespace FlexMatrix::Earth::Core{
    
class SignalBufferModel
{
public:
    
    ~SignalBufferModel() = default;

    static SignalBufferModel &GetInstance()
    {
        static SignalBufferModel instance;
        return instance;
    } ;
    
    void AddSignal(const std::vector<ChannelFrame> &matrix) ;

    int GetBufferSize() ;

    Eigen::MatrixXf GetBufferedDataIfReady() ;
    
private:
    SignalBufferModel();
private:
    // 列是信号的通道，行是信号的数据
    Eigen::MatrixXf signalBuffer_ ;
    int writePosition_;
    int readPosition_ ;
    int bufferRows_ ;
};

}

#endif
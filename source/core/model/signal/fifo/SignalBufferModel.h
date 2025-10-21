#ifndef SIGNALBUFFERMODEL_H
#define SIGNALBUFFERMODEL_H

#include <Eigen/Dense>
#include <memory>
#include "ChannelFrame.h"
#include "core/model/signal/fifo/CircularBuffer.h"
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

    void AddIMUSignal(const float ax, const float ay, const float az,
                      const float gx, const float gy, const float gz) ;
    
    void GetIMUSignal(const int &step,std::vector<float> &ax,std::vector<float> &ay,std::vector<float> &az,
                      std::vector<float> &gx,std::vector<float> &gy,std::vector<float> &gz) ;
    int GetIMUBufferSize() ;
    
    void AddSignal(const std::vector<ChannelFrame> &matrix) ;

    int GetBufferSize() ;

    Eigen::MatrixXf GetBufferedDataIfReady() ;

    // ETOCO 
    void AddETOCOSignal(const std::vector<ChannelFrame> &matrix) ;

    int GetETOCOBufferSize() ;

    Eigen::MatrixXf GetETOCOBufferedDataIfReady() ;
    
private:
    SignalBufferModel();
private:
    // 列是信号的通道，行是信号的数据
    Eigen::MatrixXf signalBuffer_ ;
    int writePosition_;
    int readPosition_ ;
    int bufferRows_ ;

    // 宫缩信号数据
    Eigen::MatrixXf eTOCOSignalBuffer_ ;
    int eTOCOWritePosition_;
    int eTOCOReadPosition_ ;
    int eTOCOBufferRows_ ;

    std::unique_ptr<CircularBuffer<float>> axBuffer_ ;
    std::unique_ptr<CircularBuffer<float>> ayBuffer_ ;
    std::unique_ptr<CircularBuffer<float>> azBuffer_ ;
    std::unique_ptr<CircularBuffer<float>> gxBuffer_ ;
    std::unique_ptr<CircularBuffer<float>> gyBuffer_ ;
    std::unique_ptr<CircularBuffer<float>> gzBuffer_ ;
};

}

#endif
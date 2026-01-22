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

    void AddIMUSignal(const double ax, const double ay, const double az,
                      const double gx, const double gy, const double gz) ;
    
    void GetIMUSignal(const int &step,std::vector<double> &ax,std::vector<double> &ay,std::vector<double> &az,
                      std::vector<double> &gx,std::vector<double> &gy,std::vector<double> &gz) ;
    int GetIMUBufferSize() ;
    
    void AddSignal(const std::vector<ChannelFrame> &matrix) ;

    int GetBufferSize() ;

    Eigen::MatrixXf GetBufferedDataIfReady() ;

    // ETOCO 
    void AddETOCOSignal(const std::vector<ChannelFrame> &matrix) ;

    int GetETOCOBufferSize() ;

    Eigen::MatrixXf GetETOCOBufferedDataIfReady() ;

    void Reset() ;
    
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

    std::unique_ptr<CircularBuffer<double>> axBuffer_ ;
    std::unique_ptr<CircularBuffer<double>> ayBuffer_ ;
    std::unique_ptr<CircularBuffer<double>> azBuffer_ ;
    std::unique_ptr<CircularBuffer<double>> gxBuffer_ ;
    std::unique_ptr<CircularBuffer<double>> gyBuffer_ ;
    std::unique_ptr<CircularBuffer<double>> gzBuffer_ ;
};

}

#endif
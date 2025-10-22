#include "SignalBufferModel.h"
#include "core/common/logger.h"
#include "core/config/EHGCoreConfig.h"

namespace FlexMatrix::Earth::Core{

SignalBufferModel::SignalBufferModel()
{
    
    int channelNumber = EHGCoreConfig::GetInstance().GetChannelNumber() ;
    
    int offlineAnalysisSingleChannelSignalWindowsSize = EHGCoreConfig::GetInstance().GetOfflineAnalysisSingleChannelSignalWindowsSize() ;
    bufferRows_ = offlineAnalysisSingleChannelSignalWindowsSize * 2 ;
    signalBuffer_.resize(bufferRows_,channelNumber) ;
    writePosition_ = 0 ;
    readPosition_ = 0 ;

    // ETOCO信号缓冲区初始化
    int eTOTOWindowsSize = EHGCoreConfig::GetInstance().GetETOCOWindowsSize() ;
    eTOCOBufferRows_ = eTOTOWindowsSize * 2 ;
    eTOCOSignalBuffer_.resize(eTOCOBufferRows_,channelNumber) ;
    eTOCOWritePosition_ = 0 ;
    eTOCOReadPosition_ = 0 ;    

    int fetalMovementWindowsSize = EHGCoreConfig::GetInstance().GetFetalMovementWindowsSize() ;
    axBuffer_ = std::make_unique<CircularBuffer<double>>(fetalMovementWindowsSize) ;
    ayBuffer_ = std::make_unique<CircularBuffer<double>>(fetalMovementWindowsSize) ;         
    azBuffer_ = std::make_unique<CircularBuffer<double>>(fetalMovementWindowsSize) ;         
    gxBuffer_ = std::make_unique<CircularBuffer<double>>(fetalMovementWindowsSize) ;         
    gyBuffer_ = std::make_unique<CircularBuffer<double>>(fetalMovementWindowsSize) ;         
    gzBuffer_ = std::make_unique<CircularBuffer<double>>(fetalMovementWindowsSize) ;
}

void SignalBufferModel::AddSignal(const std::vector<ChannelFrame> &matrix)
{
    #if 0
        矩阵的格式必须是如下的：
        ch1 ch2 ch3 ch4 ch5 ch6 ch7 ch8 .... ch16
        1  2   3   4   5   6   7   8 .......16
        1  2   3   4   5   6   7   8 .......16
    #endif
    EHGCoreConfig::GetInstance().CheckIsInit() ;
    // LOGGER_DEBUG("data size is {}",matrix.size()) ;
    for (size_t dataIndex = 0; dataIndex < matrix.size(); dataIndex++)
    {
        auto ch = matrix.at(dataIndex) ;
        if (ch.getChannelNumber() != EHGCoreConfig::GetInstance().GetChannelNumber())
        {
            LOGGER_ERROR("The channel number is not equal to the config channel number!") ;
            throw std::runtime_error("The channel number is not equal to the config channel number!") ;
        }
        
        Eigen::Map<Eigen::RowVectorXf> row(ch.getData().data(), ch.getChannelNumber() );
        signalBuffer_.row(writePosition_) = row ;
        writePosition_ = (writePosition_ + 1) % bufferRows_;
    }
}



int SignalBufferModel::GetBufferSize() 
{
    return (writePosition_ - readPosition_ + bufferRows_) % bufferRows_ ;   
}

Eigen::MatrixXf SignalBufferModel::GetBufferedDataIfReady()
{
    Eigen::MatrixXf bufferedData ;
    if (writePosition_ == readPosition_)
    {
        LOGGER_WARN("The buffer is empty!") ;
        return bufferedData ;
    }
    int bufferSize = GetBufferSize() ;
    if(writePosition_ > readPosition_)
    {
        bufferedData = signalBuffer_.middleRows(readPosition_, bufferSize) ;
    }
    else
    {
        bufferedData = signalBuffer_.middleRows(readPosition_, bufferRows_ - readPosition_) ;
        bufferedData.conservativeResize(bufferedData.rows() + writePosition_,bufferedData.cols()) ;
        bufferedData.bottomRows(writePosition_) = signalBuffer_.topRows(writePosition_) ;
    }
    int step = EHGCoreConfig::GetInstance().GetOnlineStep() ;
    // readPosition_ = (readPosition_ + bufferSize) % bufferRows_ ;
    readPosition_ = (readPosition_ + step) % bufferRows_ ;
    return bufferedData ;
}

void SignalBufferModel::AddETOCOSignal(const std::vector<ChannelFrame> &matrix) 
{
    EHGCoreConfig::GetInstance().CheckIsInit() ;
    // LOGGER_DEBUG("data size is {}",matrix.size()) ;
    for (size_t dataIndex = 0; dataIndex < matrix.size(); dataIndex++)
    {
        auto ch = matrix.at(dataIndex) ;
        if (ch.getChannelNumber() != EHGCoreConfig::GetInstance().GetChannelNumber())
        {
            LOGGER_ERROR("The channel number is not equal to the config channel number!") ;
            throw std::runtime_error("The channel number is not equal to the config channel number!") ;
        }
        
        Eigen::Map<Eigen::RowVectorXf> row(ch.getData().data(), ch.getChannelNumber() );
        eTOCOSignalBuffer_.row(eTOCOWritePosition_) = row ;
        eTOCOWritePosition_ = (eTOCOWritePosition_ + 1) % eTOCOBufferRows_;
    }
}

int SignalBufferModel::GetETOCOBufferSize() 
{
    return (eTOCOWritePosition_ - eTOCOReadPosition_ + eTOCOBufferRows_) % eTOCOBufferRows_ ;   
}

Eigen::MatrixXf SignalBufferModel::GetETOCOBufferedDataIfReady() 
{
    Eigen::MatrixXf bufferedData ;
    if (eTOCOWritePosition_ == eTOCOReadPosition_)
    {
        LOGGER_WARN("The buffer is empty!") ;
        return bufferedData ;
    }
    int bufferSize = GetETOCOBufferSize() ;
    if(eTOCOWritePosition_ > eTOCOReadPosition_)
    {
        bufferedData = eTOCOSignalBuffer_.middleRows(eTOCOReadPosition_, bufferSize) ;
    }
    else
    {
        bufferedData = eTOCOSignalBuffer_.middleRows(eTOCOReadPosition_, eTOCOBufferRows_ - eTOCOReadPosition_) ;
        bufferedData.conservativeResize(bufferedData.rows() + eTOCOWritePosition_,bufferedData.cols()) ;
        bufferedData.bottomRows(eTOCOWritePosition_) = eTOCOSignalBuffer_.topRows(eTOCOWritePosition_) ;
    }
    int step = EHGCoreConfig::GetInstance().GetETOCOOnlineStep() ;
    // readPosition_ = (readPosition_ + bufferSize) % bufferRows_ ;
    eTOCOReadPosition_ = (eTOCOReadPosition_ + step) % eTOCOBufferRows_ ;
    return bufferedData ;
}

void SignalBufferModel::AddIMUSignal(const double ax, const double ay, const double az,
                      const double gx, const double gy, const double gz) 
{
    axBuffer_->Add(ax) ;
    ayBuffer_->Add(ay) ;
    azBuffer_->Add(az) ;
    gxBuffer_->Add(gx) ;
    gyBuffer_->Add(gy) ;
    gzBuffer_->Add(gz) ;
}

int SignalBufferModel::GetIMUBufferSize() 
{
    int size = axBuffer_->Size() ;
    return size ;
}

void SignalBufferModel::GetIMUSignal(const int &step,std::vector<double> &ax,std::vector<double> &ay,std::vector<double> &az,
                      std::vector<double> &gx,std::vector<double> &gy,std::vector<double> &gz)
{
    axBuffer_->GetWindow(step, ax);
    ayBuffer_->GetWindow(step, ay);
    azBuffer_->GetWindow(step, az);
    gxBuffer_->GetWindow(step, gx);
    gyBuffer_->GetWindow(step, gy);
    gzBuffer_->GetWindow(step, gz);
}

}
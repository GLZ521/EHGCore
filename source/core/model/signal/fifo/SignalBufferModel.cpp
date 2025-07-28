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

}
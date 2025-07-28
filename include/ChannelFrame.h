 /// @file EHGSignals.h
 /// @brief EHGSignals 
 /// @createtime 2025-05-21

#ifndef CHANNELFRAME_H
#define CHANNELFRAME_H

#include <vector>
namespace FlexMatrix::Earth::Core{

// Each channel contains a single data point
class ChannelFrame{
public:
    ChannelFrame(int channelNumber, const std::vector<float>& data)
        : channelNumber_(channelNumber), data_(data) {}

    int getChannelNumber() const { return channelNumber_; }
    std::vector<float>& getData()  { return data_; }

private:
    int channelNumber_ ;
    std::vector<float> data_ ;
} ;

}

#endif
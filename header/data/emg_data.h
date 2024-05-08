//
// Created by JasonChen on 2023/11/13.
//

#ifndef ALGORITHM_EMG_DATA_H
#define ALGORITHM_EMG_DATA_H
#include "single_channel_data.h"
#include "constant.h"
#include "string"
#include <iostream>

class EmgData {
private:
    const int channels ;
    SingleChannelData *channelsData;
    const int window_size ;
    const int window_step ;
private:
    SingleChannelData *getChannel(int c) ;
public:
    explicit EmgData(int channel_total_number,int win_size, int win_step);
    virtual ~EmgData();
    void write(int ch , float f) ;
    float get(int ch,int index) ;
    bool is_full() ;
    void reset() ;
    void clear() ;
    int getSingleChannelSize() ;
    const int getChannels() const;
    bool isChannelsAlignment() ;
};


#endif //ALGORITHM_EMG_DATA_H

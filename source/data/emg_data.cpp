//
// Created by JasonChen on 2023/11/13.
//

#include "emg_data.h"

EmgData::EmgData(int channel_total_number,int win_size, int win_step)
:
channels(channel_total_number),
window_size(win_size),
window_step(win_step)
{
    channelsData = new SingleChannelData[channels] ;
    for (int i = 0; i < channels; ++i) {
        SingleChannelData *channel = getChannel(i) ;
        if (nullptr == channel){
            throw "invalid channel" ;
        }
        channel->init(i, win_size) ;
    }
}

EmgData::~EmgData() {
    delete[] channelsData ;
}

SingleChannelData *EmgData::getChannel(int c) {
    if ((c >= channels) || (c < 0)){
        throw "new ArrayIndexOutOfBoundsException()" ;
    }
    return &(channelsData[c]) ;
//    return  channelsData[c] ;
}

void EmgData::write(int ch, float f) {
    SingleChannelData *channel = getChannel(ch) ;
    if (nullptr == channel){
        throw "invalid channel" ;
    }
    channel->write(f) ;
}

int EmgData::getSingleChannelSize() {
    SingleChannelData *channel = getChannel(0) ;
    if (nullptr == channel){
        throw "invalid channel" ;
    }
    return channel->size() ;
}

float EmgData::get(int ch, int index) {
    SingleChannelData *channel = getChannel(ch) ;
    if (nullptr == channel){
        throw "invalid channel" ;
    }
    return channel->get(index);
}

bool EmgData::is_full() {
    return getSingleChannelSize() >= window_size ;
}

void EmgData::reset() {
    for (int i = 0; i < channels; ++i) {
        SingleChannelData *channel = getChannel(i) ;
        if (nullptr == channel){
            throw "invalid channel" ;
        }
        channel->reset(window_step) ;
    }
}

void EmgData::clear() {
    for (int i = 0; i < channels; ++i) {
        SingleChannelData *channel = getChannel(i) ;
        if (nullptr == channel){
            throw "invalid channel" ;
        }
        channel->clear() ;
    }
}

const int EmgData::getChannels() const {
    return channels;
}

bool EmgData::isChannelsAlignment() {
    int s = getSingleChannelSize() ;
    for (int i = 0; i < channels; ++i) {
        SingleChannelData *channel = getChannel(i) ;
        if (nullptr == channel){
            throw "invalid channel" ;
        }
        if (s != channel->size()){
            return false ;
        }
    }
    return true ;
}





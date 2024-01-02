#include "single_channel_data.h"


__attribute__((unused)) SingleChannelData::SingleChannelData(int ch,int capacity )
:
current_channel(ch)
,
w(0)
,
r(0)
{
    init(ch,capacity) ;
}

void SingleChannelData::init(int ch, int size) {
    current_channel = ch ;
    this->capacity = size * 3 / 2 ;
    this->data = new float[capacity]{} ;
}

SingleChannelData::~SingleChannelData() {
    delete []data ;
}

SingleChannelData::SingleChannelData() = default;


void SingleChannelData::write(float f) {
    if (w < 0){
        throw "outOfRange" ;
    }
    data[w] = f ;
    w++ ;
    if ((w >= capacity)){
        w = 0 ;
    }
}

float SingleChannelData::get(int index){
    if ((index >= capacity) || (index < 0)){
        throw "ArrayIndexOutOfBoundsException" ;
    }
    index = r+index ;
    if (index >= capacity){
        index = index - capacity ;
    }
    return data[index] ;
}

int SingleChannelData::size() const {
    if (w >= r) {
        return w - r;
    }else{
        return capacity - r + w;
    }
}

void SingleChannelData::reset(int readStep){
    r = r+readStep ;
    if ((r >= capacity)){
        r = r - capacity ;
    }
}

int SingleChannelData::getCurrentChannel() const {
    return current_channel;
}

void SingleChannelData::clear() {
    w=r = 0 ;
}















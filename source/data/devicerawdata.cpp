#include "devicerawdata.h"


DeviceRawData::~DeviceRawData() {
    delete[] this->data ;
}

DeviceRawData::DeviceRawData(const int channelCount) : totalChannelCount{channelCount}{
    this->data = new ChannelRawData[channelCount]{} ;
    for (int i = 0; i < channelCount; ++i) {
        this->data[i].setCapacity(FILTER_DATA_CACHE_SIZE * 3 / 2,FILTER_DATA_CACHE_SIZE) ;
    }
}

ChannelRawData *DeviceRawData::getRawDataItem(int channelNumber) {
    if ((channelNumber >= this->totalChannelCount) || (channelNumber < 0)){
        cout << ("current index:%1, capacity:%2" , channelNumber, totalChannelCount) << endl;
        throw "out of range" ;
    }
    return &this->data[channelNumber] ;
}

void DeviceRawData::write(int channelNumber, double d) {
    getRawDataItem(channelNumber)->write(d) ;
}

void DeviceRawData::filter(int channelNumber,int size,double *dest) {
    getRawDataItem(channelNumber)->filter(dest,size) ;
}

RemoveSpikeStatus DeviceRawData::remove_peak_noise(int channelNumber,double &d, int &spike_point_number, float &spike_value) {
    return getRawDataItem(channelNumber)->remove_peak_noise(d,spike_point_number, spike_value) ;
}




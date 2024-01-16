#ifndef DEVICERAWDATA_H
#define DEVICERAWDATA_H
#include "channelrawdata.h"
#include "constant.h"
#include "iostream"
using namespace std ;


class DeviceRawData
{
private:
    const int totalChannelCount ;
    ChannelRawData *data ;

public:
    explicit DeviceRawData(int channelCount);
    ~DeviceRawData() ;
    void write(int channelNumber,double d) ;
    void filter(int channelNumber, int size,double *dest) ;
    void remove_peak_noise(int channelNumber,double d) ;

private:
    ChannelRawData *getRawDataItem(int channelNumber) ;
};

#endif // DEVICERAWDATA_H

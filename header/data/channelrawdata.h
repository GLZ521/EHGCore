#ifndef CHANNELRAWDATA_H
#define CHANNELRAWDATA_H


#ifdef Q_OS_WIN
#define __attribute__(x)
#endif

//#define EXTERNAL_FILTER_CALL_ON
#define EXTERNAL_FILTER_CALL_OFF
#define WAVE_FILTER_ON
#include "wave_filter.h"

class ChannelRawData
{
private:
    int capacity ;
    int filterSize ;
    double *data ;
    double *filterData1_98 ;
    double *filterData50 ;

    double *filterDataDot5_30 ;
    double *filterDataDot5_98 ;

    int filterData50W = 0 ;
    int filterData1_98W = 0 ;

    int filterDataDot5_30W = 0 ;

    int filterDataDot5_98W = 0 ;

    int w = 0;
public:
    ChannelRawData() ;
    __attribute__((unused)) ChannelRawData(int capacity,int filterSize );
    ~ChannelRawData() ;
    void setCapacity(int capacity,int filterSize ) ;
    void write(double f) ;
    void filter(double *dest ,int newDataSize) ;
};

#endif // CHANNELRAWDATA_H

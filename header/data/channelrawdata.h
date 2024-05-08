#ifndef CHANNELRAWDATA_H
#define CHANNELRAWDATA_H


#ifdef Q_OS_WIN
#define __attribute__(x)
#endif

//#define EXTERNAL_FILTER_CALL_ON
#define EXTERNAL_FILTER_CALL_OFF
#define WAVE_FILTER_ON
#include "wave_filter.h"
#include "constant.h"
#include "memory.h"
#include "math.h"
#include <iostream>

enum RemoveSpikeStatus{
    UNKNOWN,NORMAL, SPIKING,SPIKE_FIRST_DISAPPEARANCE
};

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
    //定义实时过程中进行到整个1000数组的什么位置
    int loc=0;
    /**
     * android 通过jni来调用
     * 此类用于维护单个通道中的数据。可以是原始数据，滤波后的数据。
     * 也可以把它当作一个数据流的缓存。
     * median_sorted_array：用来维护一个有序数组
     */
    const static int median_sorted_size = 2*(0.06 * FS) +1 ;
    float median_sorted_array[median_sorted_size] ;

    // 用来维护median_sorted_array 有序数组中原始顺序，数组内容代表的是median_sorted_array的序号
    // 此数组是循环数组，搭配last_remove_index_in_position_of_data_in_sorted_array
    int  positions_of_data_in_sorted_array[median_sorted_size] ;
    // 搭配positions_of_data_in_sorted_array来使用，可以理解为最后一个元素在有序数组中的位置
    int  last_remove_index_in_position_of_data_in_sorted_array ;

    /*
     * 实现max_sc流程
     */
    const static int pvsc = 2 ;
    const static int max_sc_windows = 1000 ;// 1个点，
    const static int max_sc_position = max_sc_windows - max_sc_windows*pvsc/100 ;
    float max_sc_sorted_array[max_sc_windows] ;
    int index_array_in_max_sc[max_sc_windows] ;
    int last_remove_position_in_index_array_in_max_sc ;

    // 去除尖峰
    float last_value_less_max_sc = 0 ;
    float last_value = 0 ;
    int value_greater_than_max_sc_number = 0 ;

public:
    ChannelRawData() ;
    __attribute__((unused)) ChannelRawData(int capacity,int filterSize );
    ~ChannelRawData() ;
    void setCapacity(int capacity,int filterSize ) ;
    void write(double f) ;
    void filter(double *dest ,int newDataSize) ;
    RemoveSpikeStatus remove_peak_noise(double &d, int &spike_point_number, float &spike_value) ;
    void low_pass_filter(double *dest ,int newDataSize) ;
};

#endif // CHANNELRAWDATA_H

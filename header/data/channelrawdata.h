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
     * XXX: 能否用来实现/优化Medfilt1 函数，把Medfilt1的大循环在一些流处理中计算掉，从而来实现优化。效果如何对比？？？
     * FIXME：即使能实现 耦合程度非常高....., 此部分不利于后续算法调整.....
     * XXX：Medfilt1这个函数的功能是不是用于中值滤波？
     *
     */
    const static int median_sorted_size = 2*(0.06 * FS) +1 ;
    float median_sorted_array[median_sorted_size] ;
    /** --> 1,3,2,5,6 * 0
     * --> 3,2,5,6,4 * 1
     * median_sorted_array: 1,2,3,5,6
     * positions_of_data_in_sorted_array: 0,1,2,3,4
     * 循环数组。最后进入数据一个数组存放的位置是：last_remove_index_in_position_of_data_in_sorted_array -1。
     * 1: 3,1,5,2,8,6   size:6 median_sorted_size
     *      positions_of_data_in_sorted_array: 0,1,2,3,4,5.  positions_of_data_in_sorted_array[0] = 2 ;
     *      last_remove_index_in_position_of_data_in_sorted_array: 0
     *      median_sorted_array: 1,2,3,5,6,8
     * 2: 3,1,5,2,8,6,4 -> 1,5,2,8,6,4
     *      median_sorted_array: 1,2,4,5,6,8 ->> 不用再排序了
     *      positions_of_data_in_sorted_array: 6,1,2,3,4,5
     *      last_remove_index_in_position_of_data_in_sorted_array: 1
     */
    int  positions_of_data_in_sorted_array[median_sorted_size] ;
    int  last_remove_index_in_position_of_data_in_sorted_array ; // 0, 1,2,3,4
    /**
     XXX: 实现maxsc
        maxsc原理：
            1. 针对窗中的数据升序排序。
            2. 排序后取xad0.size()*pvsc/100 的值
        优化：
            · pvsc 取 2。
            · 取max sc窗的大小为1000，设变量win
            · 定义类MaxScItem 存储max_sc 所用到的元素，包括当前值，已经进入max_sc的顺序
            · 因为排序后只取 win*pvsc/100 的数组，则设MaxScItem 数组，数组大小为 win*pvsc/100。数组名称为max_sc_sorted_array
            · 需有一个变量记录当前通道已经处理了多少个点了，设变量为long max_sc_point_number.
            · 需要有一个变量记录max_sc_sorted_array中所在点的最小值，设min_point_index
            · 当有新数据进来时：
                ·· 先将当前的点数max_sc_point_number 与 max_sc_sorted_array[min_point_index].index 比较
                ·· 如果max_sc_point_number - max_sc_sorted_array[min_point_index].index >= win 那么
                ··· max_sc_sorted_array[min_point_index]需要被移除，移除之后排序数组少了一个值，从哪里填充？？？？？是个大问题.....
                ··· 放一个缓存，用于存储当前的1000个数据，当被移除的时候，
            XXXX 方法方式都不行，还是要参考中位值的方式
            3. 则设 已排序数组大小为 win*2/100 设变量max_sc_sorted_array
            4. 需有一个数组记录max_sc_sorted_array 进入数组的顺序 设变量 max_sc_sorted_array_index
            5. 需要有一个变量记录当前已经存储了多少个点，设变量max_sc_index
            6. 需要有一个变量记录max_sc_sorted_array_index 最小的值所在的索引 设变量为
            6. 当有新数据来时：
                1） 先把当前的值与 max_sc_sorted_array[0]比较
                    a) 如果当前的值比
                ） max_sc_index++
     */
    const static int pvsc = 2 ;
    const static int max_sc_windows = 1000 ;// 1个点，
    const static int max_sc_position = max_sc_windows - max_sc_windows*pvsc/100 ;
    float max_sc_sorted_array[max_sc_windows] ;
    int index_array_in_max_sc[max_sc_windows] ;
    int last_remove_position_in_index_array_in_max_sc ;

    // 低通滤波
    /*
     * XXX:
     *  · 低通滤波能不能向公频滤波一样，只用25个点就能达到很好的滤波效果？
     *  · 以下实现按照公频滤波的方式，效果待考证....
     */
public:
    ChannelRawData() ;
    __attribute__((unused)) ChannelRawData(int capacity,int filterSize );
    ~ChannelRawData() ;
    void setCapacity(int capacity,int filterSize ) ;
    void write(double f) ;
    void filter(double *dest ,int newDataSize) ;
    float remove_peak_noise(double d) ;
    void low_pass_filter(double *dest ,int newDataSize) ;
};

#endif // CHANNELRAWDATA_H

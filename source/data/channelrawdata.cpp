#include "channelrawdata.h"

__attribute__((unused)) ChannelRawData::ChannelRawData(int capacity,int filterSize ): capacity(capacity), filterSize(filterSize) {
    setCapacity(capacity,filterSize) ;
}

ChannelRawData::~ChannelRawData() {
    delete []data ;
}


//w就是整个数组中的实时的要写入的位置
void ChannelRawData::write(double f) {
    if (w < 0){
        throw "outOfRange" ;
    }
    data[w] = f ;
    w++ ;
    loc++;
    if ((w >= capacity)){
        w = 0 ;
    }
}

ChannelRawData::ChannelRawData() = default;

void ChannelRawData::setCapacity(int capacity, int filterSize) {
    this->capacity = capacity ;
    this->filterSize = filterSize ;
    this->data = new double[capacity]{} ;

    filterData1_98 = new double[capacity]{} ;
    filterData50 = new double[capacity]{} ;
    filterDataDot5_30 = new double[capacity]{} ;
    filterDataDot5_98 = new double[capacity] ;
    /**
     * XXX: 用来实现Medfilt1 函数。Medfilt1这个函数的功能是不是中值滤波？
     */
    memset(median_sorted_array,0,sizeof (float ) * median_sorted_size) ;
    memset(positions_of_data_in_sorted_array,0,sizeof (int ) * median_sorted_size) ;
    last_remove_index_in_position_of_data_in_sorted_array = 0 ;

    memset(max_sc_sorted_array, 0,sizeof (float) * max_sc_windows) ;
    memset(index_array_in_max_sc, 0,sizeof (int) * max_sc_windows) ;
    last_remove_position_in_index_array_in_max_sc = 0 ;
}

/**
 * 3 point .filter
 * @param dest
 * @param newDataSize
 */
void ChannelRawData::filter(double *dest , int newDataSize) {
#ifdef EXTERNAL_FILTER_CALL_ON
    auto *dataForFilter = new double[this->filterSize] ;

    int start = w - filterSize ;
    if (start < 0){
        /*
        超过量程
         */
        start = start + capacity ;
    }
    for (int i = 0;i < filterSize;i++){
        int index = start+i ;
        double f ;
        if (index >= capacity){
            f =  data[index-capacity];
        }else{
            f =  data[index];
        }
        dataForFilter[i] = f ;
    }
    if(algorithm->filter(dataForFilter,this->filterSize, dest,newDataSize) <= 0){
        qDebug()<<"error" ;
    }
    delete[] dataForFilter ;
#else
    /*
     * XXX: 一个通道，来一个点。用那种方式来低通&陷波滤波
     * data: 某个通道的原始数据数组，大概25*1.5的循环数组 ，25是滤波的点数
     * newDataSize: 3 每次来三个点。data.len-4 ~data.len-1 最新的数据 data[0]~data[len-4] 历史数据
     */
    filterData50W = WaveFilter::filterRealtime200HZ_47_53(data,capacity,w,filterData50,capacity,filterData50W,newDataSize) ;
    filterData1_98W = WaveFilter::filterRealtime200HZ_dot_1_98(filterData50,capacity,filterData50W,filterData1_98,capacity,filterData1_98W,newDataSize) ;
    filterDataDot5_30W = WaveFilter::filterRealtime200HZ_dot_5_30(filterData1_98,capacity,filterData1_98W,filterDataDot5_30,capacity,filterDataDot5_30W,newDataSize) ;
    #ifdef WAVE_FILTER_ON
    int start = filterDataDot5_30W - newDataSize ;
    if (start < 0){
        start += capacity ;
    }

    for (int i = 0 ;i < newDataSize;i++){
        int index = start + i ;
        if (index >= capacity){
            index -= capacity ;
        }
        dest[i] = filterDataDot5_30[index] ;
    }
    #else
    int start = w - newDataSize ;
    if (start < 0){
        /*
        超过量程
         */
        start = start + capacity ;
    }

    for (int i = 0 ;i < newDataSize;i++){
        int index = start + i ;
        if (index >= capacity){
            index -= capacity ;
        }
        dest[i] = data[index] ;
    }
    #endif
#endif
}

/**
 *  FIXME: 待验证
 *  某一个通道的缓存值，25缓存原始数据，做滤波。1000缓存滤波后的，做maxsc. 每次来一个点
 * @param d
 * @return
 */
RemoveSpikeStatus ChannelRawData::remove_peak_noise(double &d, int &spike_point_number, float &spike_value) {
    // XXX: 以下是实现 medfilt1mit 功能部分，相对于medfilt1mit 少了在头部和尾部插值并处理部分
    // 获取到已排序数组中，需要移除的索引
    int should_remove_index = positions_of_data_in_sorted_array[last_remove_index_in_position_of_data_in_sorted_array] ;
    // 获取到需要移除的数据，并替换
    median_sorted_array[should_remove_index] = d ;
    int last_item_index = 0 ;
    // 移动当前数据，即更新last_value_index
    bool is_move_to_right = false ;
    if (
            (0 == should_remove_index)
            ||
                    ( (should_remove_index != median_sorted_size -1) && (median_sorted_array[should_remove_index] > median_sorted_array[should_remove_index+1]))
            ){
        is_move_to_right = true ;
    }
    if(is_move_to_right){
        for (int k = should_remove_index+1; k < median_sorted_size; ++k) {
            if (median_sorted_array[k - 1] > median_sorted_array[k]) {
                float temp = median_sorted_array[k - 1];
                median_sorted_array[k - 1] = median_sorted_array[k];
                median_sorted_array[k] = temp;
            } else {
                last_item_index = k -1 ;
                break;
            }
        }
    }else{
        for (int k = should_remove_index -1; k >=0 ; --k) {
            if (median_sorted_array[k] > median_sorted_array[k+1]) {
                float temp = median_sorted_array[k];
                median_sorted_array[k] = median_sorted_array[k+1];
                median_sorted_array[k+1] = temp;
            } else {
                last_item_index = k +1 ;
                break;
            }
        }
    }
    // 更新当前循环数组中的值。
    positions_of_data_in_sorted_array[last_remove_index_in_position_of_data_in_sorted_array] = last_item_index ;
    // 指向下一个需要移除的元素
    last_remove_index_in_position_of_data_in_sorted_array++ ;
    if (last_remove_index_in_position_of_data_in_sorted_array >= median_sorted_size){
        last_remove_index_in_position_of_data_in_sorted_array = 0 ;
    }

    // XXX: 按照median_sorted_size窗口,步长为1进行移动移动，得到每个点的中位数
    float median = (0 == median_sorted_size %2) ? ((median_sorted_array[median_sorted_size/2]  + median_sorted_array[median_sorted_size/2 - 1]) / 2) : median_sorted_array[median_sorted_size/2] ;
    // FIXME: ?? xad 是啥
    double xad = abs(d - median) ;
    if (xad <= 0){
        // FIXME: ?? return 啥
        return UNKNOWN ;
    }
    // FIXME: ?? xad0 是啥？
    double xad0 = xad ;
    // FIXME 求xadm 的过程有可能比较耗时，考虑是否放在处理数据外层
    /**
     *
     * 0,1,....1000 : 排序后980个位置 原始数据0位置再排序后的990位置，980
     * 1,.....1001 : 排序后981个位置
     */
    should_remove_index = index_array_in_max_sc[last_remove_position_in_index_array_in_max_sc] ;
    max_sc_sorted_array[should_remove_index] = xad0 ;
    last_item_index = 0 ;
    is_move_to_right = false ;
    if (
            (0 == should_remove_index)
            ||
            ( (should_remove_index != max_sc_windows -1) && (max_sc_sorted_array[should_remove_index] > max_sc_sorted_array[should_remove_index+1]))
            ){
        is_move_to_right = true ;
    }
    last_item_index = 0 ;
    if(is_move_to_right){
        for (int k = should_remove_index+1; k < max_sc_windows; ++k) {
            if (max_sc_sorted_array[k - 1] > max_sc_sorted_array[k]) {
                float temp = max_sc_sorted_array[k - 1];
                max_sc_sorted_array[k - 1] = max_sc_sorted_array[k];
                max_sc_sorted_array[k] = temp;
            } else {
                last_item_index = k -1 ;
                break;
            }
        }
    }else{
        for (int k = should_remove_index -1; k >=0 ; --k) {
            if (max_sc_sorted_array[k] > max_sc_sorted_array[k+1]) {
                float temp = max_sc_sorted_array[k];
                max_sc_sorted_array[k] = max_sc_sorted_array[k+1];
                max_sc_sorted_array[k+1] = temp;
            } else {
                last_item_index = k +1 ;
                break;
            }
        }
    }
    // 更新当前循环数组中的值。
    index_array_in_max_sc[last_remove_position_in_index_array_in_max_sc] = last_item_index ;
    // 指向下一个需要移除的元素
    last_remove_position_in_index_array_in_max_sc++ ;
    if (last_remove_position_in_index_array_in_max_sc >= max_sc_windows){
        last_remove_position_in_index_array_in_max_sc = 0 ;
    }
    float xadm = max_sc_sorted_array[max_sc_position] ;
    int the = 4 ;
//    float in = xad - xadm*the ;
//    if (in < 0){
//        std::cout << in << std::endl ;
//    }

    /**
     * XXX:
     *  1. 使用一个数组存放前一个点最小值。
     *  2. 使用一个缓存，存放超过max_sc的值。并且记录当前缓存存了几个点？
     *  3. 判断当前点是否大于max_sc, 如果大于那么就忘缓存中放一个点并且缓存的记录+1。如果当前点小于等于max_sc并且缓存的记录不为0
     *      那么计算均值，并且创建记录值的数组。并把记录重置为0
     * FIXME: 待思考：
     *  1. 这是单通道的，缓存的点是非法的。那么这个函数返回啥？
     *  2. 是所有通道都准备好后再参与后续的计算，还是只要有一个通道准备好后就参与后续的计算？
     */
    spike_point_number = -1 ;
    if (xad > xadm * the){
        // 存缓存
        if (value_greater_than_max_sc_number <= 0){
            last_value_less_max_sc = last_value ;
        }
        value_greater_than_max_sc_number++ ;
        return RemoveSpikeStatus::SPIKING ;
    }else{
        if (value_greater_than_max_sc_number > 0){
//            float cache[value_greater_than_max_sc_number] = {v};
            spike_point_number = value_greater_than_max_sc_number ;
            spike_value = (d + last_value_less_max_sc) /2 ;
            value_greater_than_max_sc_number = 0 ;

            return RemoveSpikeStatus::SPIKE_FIRST_DISAPPEARANCE ;
        }
    }
    last_value = d ;
    /*
     * XXX: 需要返回以下数据：
     *      1. 未超过最大值时的值。
     *      2. 超过最大值时，遇到最后一个小值返回缓存信息
     * XXX：首先这个函数有几种状态：
     *      状态1： 数据正常，没有尖峰出现，正常返回数据
     *      状态2： 数据异常，有尖峰出现，缓存数据
     *      状态3： 数据异常，尖峰第一次消失，读取数据
     */
    return RemoveSpikeStatus::NORMAL ;
}

void ChannelRawData::low_pass_filter(double *dest, int newDataSize) {

}


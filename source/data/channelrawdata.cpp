#include "channelrawdata.h"


__attribute__((unused)) ChannelRawData::ChannelRawData(int capacity,int filterSize ): capacity(capacity), filterSize(filterSize) {
    setCapacity(capacity,filterSize) ;
}

ChannelRawData::~ChannelRawData() {
    delete []data ;
}


void ChannelRawData::write(double f) {
    if (w < 0){
        throw "outOfRange" ;
    }
    data[w] = f ;
    w++ ;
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

}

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

//void ChannelRawData::setAlgorithm(Algorithm *algorithm) {
//    this->algorithm = algorithm;
//}







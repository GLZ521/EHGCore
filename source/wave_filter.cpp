#include "wave_filter.h"

WaveFilter *WaveFilter::instance = nullptr;

double a_200HZ_dot_1_98[] = {
        1,-0.0843604199895252,-1.90335938014339,0.0768377528372997,0.910919730092237
} ;

double b_200HZ_dot_1_98[] = {
        0.954420583383375,0,-1.90884116676675,0,0.954420583383375
} ;

double a_200HZ_47_53[] = {
        1,3.90540629569571,7.46077434940525,10.5104186712940,11.6141064619583,9.47182546701731,5.97342316852614,2.86150171362813,0.700877529161471
} ;

double b_200HZ_47_53[] = {
        0.837150458193615,3.34364401845440,6.68729537726279,10.0309320553632,11.7002898381384,10.0309320553632,6.68729537726279,3.34364401845440,0.837150458193615
} ;

double a_200HZ_dot_1_30[] = {
        1,-2.74724350242820,2.77009168108149,-1.29611778399003,0.273274785519147
} ;

double b_200HZ_dot_1_30[] = {
        0.130407546378924,0,-0.260815092757848,0,0.130407546378924
} ;

double a_200HZ_1_98[] = {1,-0.161079356400323,-7.50403132450138,1.04957890778971,24.6630421132166,-2.93369287079920,-46.3683341512220,4.55961805906101,54.5405904378722,-4.25565966642937,-41.0984203716556,2.38515901828230,19.3741105482729,-0.743265951066800,-5.22368327650893,0.0993418350804510,0.616726049200011} ;
double b_200HZ_1_98[] = {0.785319074771529,0,-6.28255259817223,0,21.9889340936028,0,-43.9778681872056,0,54.9723352340070,0,-43.9778681872056,0,21.9889340936028,0,-6.28255259817223,0,0.785319074771529} ;

double a_200HZ_50[] = {1,-3.05311331771918e-16,2.62355180660524,-6.08122226439088e-16,2.31468258108911,-2.86629396097301e-16,0.685535977284663} ;
double b_200HZ_50[] = {0.827971295622376,-3.04191719090949e-16,2.48391388686713,-6.08383438181898e-16,2.48391388686713,-3.04191719090949e-16,0.827971295622376} ;

double a_200HZ_dot_5_30[] = {
        1,-2.74502469747044,2.77927520338500,-1.31169832394836,0.277577757683566
} ;
double b_200HZ_dot_5_30[] = {
        0.127623558135965,0,-0.255247116271930,0,0.127623558135965
} ;

double a_200HZ_dot_5_98[] = {
        1,-0.0665911060260387,-1.88692953194065,0.0595804345645004,0.894874344616637
} ;
double b_200HZ_dot_5_98[] = {
        0.945976856002791,0,-1.89195371200558,0,0.945976856002791
} ;

WaveFilter::WaveFilter()
{

}

WaveFilter *WaveFilter::getInstance() {
    if (nullptr == instance){
        instance = new WaveFilter ;
    }
    return instance ;
}



int WaveFilter::filterRealtime200HZ_dot_1_98(double *rawData,int rawDataLength,int rawWriteOffset,double *filterCache,int filterCacheLength,int filterWriteOffset, int dataSize){

    return filterRealtime(
            a_200HZ_dot_1_98,sizeof(a_200HZ_dot_1_98)/sizeof (a_200HZ_dot_1_98[0]),
            b_200HZ_dot_1_98, sizeof (b_200HZ_dot_1_98)/sizeof (b_200HZ_dot_1_98[0]),
            rawData,rawDataLength,rawWriteOffset,
            filterCache,filterCacheLength,filterWriteOffset,
            dataSize);
}
//
int WaveFilter::filterRealtime200HZ_47_53(double *rawData,int rawDataLength ,int rawWriteOffset,double *filterCache, int filterCacheLength,int filterWriteOffset, int dataSize){
    return filterRealtime(
            a_200HZ_47_53,sizeof(a_200HZ_47_53)/sizeof (a_200HZ_47_53[0]),
            b_200HZ_47_53, sizeof (b_200HZ_47_53)/sizeof (b_200HZ_47_53[0]),
            rawData,rawDataLength,rawWriteOffset,
            filterCache,filterCacheLength,filterWriteOffset,
            dataSize);
}

int WaveFilter::filterRealtime200HZ_dot_5_30(double *rawData,int rawDataLength,int rawWriteOffset,double *filterCache, int filterCacheLength,int filterWriteOffset, int dataSize){
//    return filterRealtime(a_200HZ_dot_5_30, b_200HZ_dot_5_30, rawData,rawWriteOffset, filterCache,filterWriteOffset,dataSize);
    return filterRealtime(
            a_200HZ_dot_5_30,sizeof(a_200HZ_dot_5_30)/sizeof (a_200HZ_dot_5_30[0]),
            b_200HZ_dot_5_30, sizeof (b_200HZ_dot_5_30)/sizeof (b_200HZ_dot_5_30[0]),
            rawData,rawDataLength,rawWriteOffset,
            filterCache,filterCacheLength,filterWriteOffset,
            dataSize);
}

//无延迟版本


int WaveFilter::filterRealtime(double *a ,int aSize, double *b,int bSize, const double *rawData,int rawDataLength,int rawWriteOffset,double *filterCache, int filterCacheLength,int filterWriteOffset, int dataSize){

    int num = bSize ;
    for (int i = 0 ;i < dataSize;i++){
        double out = 0 ;
        for (int j = 0 ;j < num;j++){
            int pos = rawWriteOffset + i-j-dataSize ;
            if (pos < 0){
                pos = pos + rawDataLength ;
            }
            out = (out + b[j] * rawData[pos]);
        }

        for (int j = 0 ;j < (num -1);j++){
            int pos = filterWriteOffset-j- 1 ;
            if (pos < 0){
                pos = pos + filterCacheLength ;
            }
            out= (out - a[j + 1] * filterCache[pos]);
        }
        filterCache[filterWriteOffset] = out ;
        if (++filterWriteOffset >= filterCacheLength ){
            filterWriteOffset=0 ;
        }
    }
    return filterWriteOffset ;
}


int WaveFilter::filterRealtimeZ(double *a ,int aSize, double *b,int bSize,double *z,int zSize,double *zf,int loc, const double *rawData,int rawDataLength,int rawWriteOffset,double *filterCache, int filterCacheLength,int filterWriteOffset, int dataSize){

    int num = bSize ;
    for (int i = 0 ;i < dataSize+zSize;i++){
        double out = 0 ;
        for (int j = 0 ;j < num;j++){
            int pos = rawWriteOffset + i-j-dataSize ;
            if (pos < 0){
                pos = pos + rawDataLength ;
            }
            out = (out + b[j] * rawData[pos]);
        }

        for (int j = 0 ;j < (num -1);j++){
            int pos = filterWriteOffset-j- 1 ;
            if (pos < 0){
                pos = pos + filterCacheLength ;
            }
            out= (out - a[j + 1] * filterCache[pos]);
        }
        if(zSize!=0)
            if (loc-dataSize+i<zSize)
                out+=z[loc-dataSize+i];
        filterCache[filterWriteOffset] = out ;
        if (++filterWriteOffset >= filterCacheLength ){
            filterWriteOffset=0 ;
        }
    }
    filterWriteOffset=filterCacheLength-zSize;
    for(int i=0;i<zSize;i++){
        zf[i]=filterCache[filterWriteOffset+i+1];
    }
    return filterWriteOffset ;
}





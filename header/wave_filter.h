#ifndef ALGORITHM_H
#define ALGORITHM_H

class WaveFilter
{
private:
    static WaveFilter *instance ;
private:
    WaveFilter();
    WaveFilter(const WaveFilter&)  ;
    WaveFilter & operator = (const WaveFilter&) ;
public:
    static WaveFilter *getInstance();

    static int filterRealtime(double *a ,int aSize, double *b,int bSize, const double *rawData,int rawDataLength,int rawWriteOffset,double *filterCache, int filterCacheLength,int filterWriteOffset, int dataSize) ;
    static int filterRealtime200HZ_47_53(double *rawData,int rawDataLength ,int rawWriteOffset,double *filterCache, int filterCacheLength,int filterWriteOffset, int dataSize) ;
    static int filterRealtime200HZ_dot_1_98(double *rawData,int rawDataLength,int rawWriteOffset,double *filterCache,int filterCacheLength,int filterWriteOffset, int dataSize) ;
    static int filterRealtime200HZ_dot_5_30(double *rawData,int rawDataLength,int rawWriteOffset,double *filterCache, int filterCacheLength,int filterWriteOffset, int dataSize) ;

    static int filterRealtimeZ(double *a, int aSize, double *b, int bSize, double *z,int zSize,double *zf,int loc,const double *rawData, int rawDataLength,int rawWriteOffset, double *filterCache, int filterCacheLength, int filterWriteOffset,int dataSize);
};

#endif // ALGORITHM_H

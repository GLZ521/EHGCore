
#ifndef SINGLE_CHANNEL_DATA_H
#define SINGLE_CHANNEL_DATA_H
#ifdef _WIN32
#define __attribute__(x)
#endif

/**
 * @bref 单通道数据存储，使用数组进行循环读写。
 */
class SingleChannelData
{
private:
    int capacity ;
    float *data ;
    int w = 0;
    int r = 0 ;
    int current_channel = 0 ;
public:
    SingleChannelData() ;
    __attribute__((unused)) explicit SingleChannelData(int ch,int capacity );
    ~SingleChannelData() ;
    void init(int ch,int size ) ;
    void write(float f) ;
    int getCurrentChannel() const;
    float get(int index) ;
    int size() const ;
    void reset(int readStep) ;
    void clear() ;
};

#endif // SINGLE_CHANNEL_DATA_H

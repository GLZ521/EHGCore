//
// Created by JasonChen on 2023/5/8.
//

#include "crc_util.h"

namespace CrcUtils{

//uint16_t crc16(uint8_t *arr_buff, uint16_t Len)
u16 crc16(const byte *buff, int Len)
{
    unsigned short CrcDate = 0xFFFF;

    for(int j=0; j<Len; j++)
    {
        CrcDate = CrcDate^(buff[j]);
        for (char i=0; i<8; i++)
        {
            if((CrcDate&0x0001)>0)
            {
                CrcDate >>= 1;
                CrcDate ^= 0xa001;
            }
            else
            {
                CrcDate >>= 1;
            }
        }
    }
    return CrcDate;
}


u16 getCrc16(const vector<unsigned  char>& buff, int Len)
{
    unsigned short CrcDate = 0xFFFF;

    for(int j=0; j<Len; j++)
    {
        CrcDate = CrcDate^((u8)buff.at(j));
        for (char i=0; i<8; i++)
        {
            if((CrcDate&0x0001)>0)
            {
                CrcDate >>= 1;
                CrcDate ^= 0xa001;
            }
            else
            {
                CrcDate >>= 1;
            }
        }
    }
    return CrcDate;
}

}
//
// Created by JasonChen on 2023/5/8.
//

#ifndef QT_HIGH_DENSITY_EMG_CRCUTIL_H
#define QT_HIGH_DENSITY_EMG_CRCUTIL_H

#include <vector>

typedef unsigned char u8 ;
typedef unsigned  char byte ;
typedef unsigned short u16 ;
using namespace std ;

namespace CrcUtils{
    /**
     * Crc 16
     * @param buff  Array to be verified
     * @param Len Length of buff
     * @return crc16
     */
    u16 crc16(const byte *buff, int Len) ;
    u16 getCrc16(const vector<unsigned  char> &buff, int Len) ;
}

#endif //QT_HIGH_DENSITY_EMG_CRCUTIL_H

//
// Created by JasonChen on 2023/11/13.
//

#ifndef ALGORITHM_CONSTANT_H
#define ALGORITHM_CONSTANT_H

// NOTE 通道数，可调整，解析文件有用到。
#define CHANNELS (4)
#define START_CHANNEL (10000)
#define IMU_CHANNEL_ID (11000)
// 窗口大小，可调整
#define WINDOW_SIZE (1000)
// 步长大小，可调整
#define WINDOW_STEP (20)

#define OFFLINE_SIZE (5000)




//#define fs (1000) fs会改变
//延迟白化中的截取长度的剩余比例
#define po (0.0)
//频率在插值函数中的倍率
#define inter (2)
//延迟因子
#define R_delay (1)




#define IMU_DATA_SIZE (6)
#define TOUCH_STATUS_SIZE (CHANNELS/8 + 1)
#define EMG_SINGLE_CHANNEL_DATA_LENGTH  (3)

#define FILTER_DATA_CACHE_SIZE (25)

#define ENABLE_READING_DATA_FROM_FOLDER
//#define ENABLE_TEST_CACHE

//#define ENABLE_PARSE_FILTER

#endif //ALGORITHM_CONSTANT_H

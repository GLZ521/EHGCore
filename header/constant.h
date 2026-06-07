//
// Created by JasonChen on 2023/11/13.
//
#include <thread>

#ifndef ALGORITHM_CONSTANT_H
#define ALGORITHM_CONSTANT_H

// NOTE 通道数，可调整，解析文件有用到。
#define CHANNELS (16)
#define START_CHANNEL (10000)
#define IMU_CHANNEL_ID (11000)
// 在线窗长数据输出位置，取值范围[0-949]
#define ECG_OUT (2000)
// 在线窗口大小，可调整
// #define WINDOW_SIZE (1000)
// 在线步长大小，可调整
// #define WINDOW_STEP (75)
// 提取扩展大小
#define WINDOW_EX (50)
// 离线窗口大小，可调整
#define OFF_WINDOW_SIZE_K (3000)
// 离线步长大小，可调整
#define OFF_WINDOW_STEP_K (120000)
// 采样率大小，可调整
#define FS (250)
// 筛选后refer的个数，可调整
#define REFER_NUM (4)
// 延迟白化中的截取长度的剩余比例
#define PO (0.0)
// 频率在插值函数中的倍率
#define INTER (1)
// 延迟因子
#define R_DELAY (1)
// 在线识别中取母亲的后mother_thre个数据计算心率
#define MOTHER_THRE (15)
// 在线识别中取胎儿的后fetal_thre个数据计算心率
#define FETAL_THRE (20)
// 在线识别中计算qrsf的间隔阈值
#define FETAL_MIN_INTERVAL (50)
#define FETAL_REFERENCE_INTERVAL_MIN (64)
#define FETAL_REFERENCE_INTERVAL_MAX (124)
#define FETAL_IDEAL_INTERVAL (80)
// 在线识别中计算qrsM的间隔阈值
#define MOTHER_MIN_INTERVAL (50)
#define MOTHER_REFERENCE_INTERVAL_MIN (100)
#define MOTHER_REFERENCE_INTERVAL_MAX (180)
#define MOTHER_IDEAL_INTERVAL (140)
// 最小间隔阈值，可根据需要调整
#define MIN_INTERVAL (25)  
// 最大向前搜索点数
#define MAX_LOOKBACK (2)
// 筛选母心通道的阈值
#define MAX_HEART_RATE (1.0)
////如果offline中矩阵算错，数据往后移的步长数
// #define off_wrong_step (1)
////日志开关
// 开关FECGQRSMDet_LOG_ON日志
// #define FECGQRSMDet_LOG_ON
// 开关FecgQRSfDet_LOG_ON日志
// #define FecgQRSfDet_LoG_ON
// 开关FecgICAm FecgICAf函数日志
// #define FecgICAmf_LOG_ON
// 开关main函数查看Qm QF wm wf日志
// #define MAIN_LOG_ON
// 开关FecgQRSmCanc函数日志
// #define FecgQRSmCanc_LOG_ON
// 开关online函数日志
// #define ONLINE_LOG_ON
// 开关simulation函数日志
// #define SIMULATION_LOG_ON
// 开关offline函数日志
// #define OFFLINE_LOG_ON
// 开关FecgImpArtCanc函数日志
// #define FECGIMPARTCANC_LOG_ON
// dispike函数日志开关
// #define DISPIKE_LOG_ON
// xcorr函数日志开关
// #define XCORR_LOG_ON
// cdica函数日志开关
// #define CFICA_LOG_ON
// RR_count函数日志开关
// #define RR_COUNT_LOG_ON

////时间显示开关
// online时间显示开关
// #define ONLINE_TIME

#define IMU_DATA_SIZE (6)
#define TOUCH_STATUS_SIZE (CHANNELS / 8 + 1)
#define EMG_SINGLE_CHANNEL_DATA_LENGTH (3)

#define FILTER_DATA_CACHE_SIZE (25)

#define ENABLE_READING_DATA_FROM_FOLDER
// #define ENABLE_TEST_CACHE

// #define ENABLE_PARSE_FILTER

// #ifdef WIN32
// #define __FILE_NAME__ (strrchr(__FILE__, '\\') ? strrchr(__FILE__, '\\') + 1
// : __FILE__) #endif

// #ifdef WIN32
// #include "pthread.h"
// #define DEBUG(X) LOGGER_DEBUG("("<<__FILE_NAME__<<":"<< __FUNCTION__  <<"<"<<
// __LINE__<<">"<<") " << "< tid: " << pthread_self() << ">"<< X << ) #define
// DEBUG_STUB LOGGER_DEBUG("("<<__FILE_NAME__<<":"<< __FUNCTION__  <<"<"<<
// __LINE__<<">"<<") " << "< tid: " << pthread_self() << ">"<< ) #else
// // #define DEBUG(X) LOGGER_DEBUG("("<<__FILE__<<":"<< __FUNCTION__  <<"<"<<
// __LINE__<<">"<<") " << "< tid: " << this_thread::get_id()<< ">"<< X << )
// // #define DEBUG(X) LOGGER_DEBUG("(" << __FILE__ << ":" << __FUNCTION__ <<
// "<" << __LINE__ << ">") <tid: " << std::this_thread::get_id() << ">" << X)
// #define DEBUG(X) LOGGER_DEBUG("({}:{}<{}>) <tid: {}> {}", __FILE__,
// __FUNCTION__, __LINE__, std::this_thread::get_id(), X) #define DEBUG_STUB
// LOGGER_DEBUG("("<<__FILE_NAME__<<":"<< __FUNCTION__  <<"<"<<
// __LINE__<<">"<<") " << "< tid: " <<this_thread::get_id()<< ">"<< ) #endif
#endif // ALGORITHM_CONSTANT_H

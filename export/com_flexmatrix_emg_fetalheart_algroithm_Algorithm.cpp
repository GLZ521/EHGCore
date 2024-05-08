//
// Created by JasonChen on 2023/11/8.
//
#include "jni.h"

#include <math.h>

#include <android/log.h>

#include <cstdlib>
#include "android_buf.h"
#include "simulation.h"
#include "constant.h"
#include "live_worker.h"
#include "spike_remove_worker.h"
#include "training_worker.h"
#include "worker_data.h"
#include "emg_data.h"


// log标签
#define TAG "heart-rate-jni" // 这个是自定义的LOG的标识
#define LOGD(...) __android_log_print(ANDROID_LOG_DEBUG,TAG ,__VA_ARGS__) // 定义LOGD类型
#define LOGI(...) __android_log_print(ANDROID_LOG_INFO,TAG ,__VA_ARGS__) // 定义LOGI类型
#define LOGW(...) __android_log_print(ANDROID_LOG_WARN,TAG ,__VA_ARGS__) // 定义LOGW类型
#define LOGE(...) __android_log_print(ANDROID_LOG_ERROR,TAG ,__VA_ARGS__) // 定义LOGE类型
#define LOGF(...) __android_log_print(ANDROID_LOG_FATAL,TAG ,__VA_ARGS__) // 定义LOGF类型



EmgData android_emg_data(CHANNELS, WINDOW_SIZE, WINDOW_STEP) ;
BlockingQueue<WorkData> android_training_data_queue ;
BlockingQueue<WorkData> android_live_data_queue ;
BlockingQueue<WorkData> android_spike_data_queue ;
BlockingQueue<TrainingParameter> android_training_parameters_queue ;
LiveWorker android_live_worker ;
SpikeRemoveWorker android_spike_remove_worker ;
TrainingWorker android_training_worker ;

int android_windows_number = 0 ;
/**
 * 模拟解析解析后的文件
 */
void simulation_filter_file_in_android(string dataset_path)
{
    DEBUG(dataset_path) ;
    //将文件中的数据解析后放到内存依便后续使用
    vector<vector<float>> emg_values ;
    for (int i = 0; i < CHANNELS; ++i) {
        vector<float> c  ;
        emg_values.push_back(c) ;
    }

    bool is_filter = true ;

    parse_dataset(dataset_path,is_filter,emg_values ,CHANNELS, START_CHANNEL, IMU_CHANNEL_ID) ;
    int point_size = emg_values[0].size() ;

    DeviceRawData deviceRawData(CHANNELS);
    // 分离数据，模拟实际使用情况。存储CHANNELS的数据
    EmgData emg_data(CHANNELS, WINDOW_SIZE, WINDOW_STEP) ;
    for (int i = 0; i < point_size; ++i) {
        // 模拟实际情况，按照一个通道一次写入一个点模拟。
        for (int j = 0; j < CHANNELS; ++j) {
            double point = emg_values[j].at(i);
            emg_data.write(j, point);
        }
        this_thread::sleep_for(chrono::milliseconds(5)) ;// sleep 5ms . sample rate(200HZ)
        // 判断窗口是否已满
        if (emg_data.is_full()){
            int size = emg_data.getSingleChannelSize() ;
            MatrixXf ECG( size, CHANNELS);
            for (int m = 0; m < size; ++m) {
                for (int n = 0; n < emg_data.getChannels(); ++n) {
                    float f = emg_data.get(n,m) ;
                    ECG(m,n) = f ;
                }
            }
//            process_window(ECG, size) ;
            WorkData item ;
            item.setData(ECG) ;
            item.setWin(android_windows_number) ;
//            cout << "windows:" << windows_number << endl ;
//            while (!training_worker.isTrainingDone()){
//
//            }
            android_spike_data_queue.push(item) ;
            android_windows_number++ ;
            emg_data.reset() ;
        }
    }
}

int i = 1;

void test(){
#if 1  // 测试online的
    string timestamp_ms = "1714126690472" ;
    string cache_dir = concat_path(get_current_process_path(),4 ,"..","live","cache","online") ;
    string online_file_name = timestamp_ms+(".online.dataset.txt") ;
    string online_file_path = concat_path(cache_dir,1,online_file_name.c_str()) ;
    int row = 0 ;
    int col = 0 ;
    get_matrix_file_row_col(online_file_path, row, col) ;
    MatrixXf item ;
    file_input1(online_file_path.c_str(), item,row,col) ;
    DEBUG("< item.rows():   "<<item.rows()<<"  item.cols():   "<<item.cols());

    string Qm_file_name = timestamp_ms+(".online.Qm.txt") ;
    string Qm_file_path = concat_path(cache_dir,1,Qm_file_name.c_str()) ;
    MatrixXf Qm ;
    row = 0 ;
    col = 0 ;
    get_matrix_file_row_col(Qm_file_path, row, col) ;
    file_input1(Qm_file_path.c_str(), Qm,row,col) ;
    DEBUG("< Qm.rows():   "<<Qm.rows()<<"  Qm.cols():   "<<Qm.cols());

    string Wm_file_name = timestamp_ms+(".online.Wm.txt") ;
    string Wm_file_path = concat_path(cache_dir,1,Wm_file_name.c_str()) ;
    MatrixXf Wm ;
    row = 0 ;
    col = 0 ;
    get_matrix_file_row_col(Wm_file_path, row, col) ;
    file_input1(Wm_file_path.c_str(), Wm,row,col) ;
    DEBUG("< Wm.rows():   "<<Wm.rows()<<"  Wm.cols():   "<<Wm.cols());

    string Qf_file_name = timestamp_ms+(".online.Qf.txt") ;
    string Qf_file_path = concat_path(cache_dir,1,Qf_file_name.c_str()) ;
    MatrixXf Qf ;
    row = 0 ;
    col = 0 ;
    get_matrix_file_row_col(Qf_file_path, row, col) ;
    file_input1(Qf_file_path.c_str(), Qf,row,col) ;
    DEBUG("< Qf.rows():   "<<Qf.rows()<<"  Qf.cols():   "<<Qf.cols());

    string Wf_file_name = timestamp_ms+(".online.Wf.txt") ;
    string Wf_file_path = concat_path(cache_dir,1,Wf_file_name.c_str()) ;
    MatrixXf Wf ;
    row = 0 ;
    col = 0 ;
    get_matrix_file_row_col(Wf_file_path, row, col) ;
    file_input1(Wf_file_path.c_str(), Wf,row,col) ;
    DEBUG("< Wf.rows():   "<<Wf.rows()<<"  Wf.cols():   "<<Wf.cols());

    int fs = 200 ;
    MatrixXf Semf = MatrixXf::Zero(WINDOW_SIZE,1);
    ///母亲心电信号的窗长输出
    MatrixXf Sem  = MatrixXf::Zero(WINDOW_SIZE,1);
    ///胎儿心电信号的窗长输出
    MatrixXf Sef  = MatrixXf::Zero(WINDOW_SIZE,1);
    ///母亲QRS波所在位置
    MatrixXi qrsM = MatrixXi::Zero(1,1);
    ///胎儿QRS波所在位置
    MatrixXi qrsf = MatrixXi::Zero(1,1);
    ///母亲和胎儿心率
    int mhr = 97, fhr = 173;
    double ontime = 0;
    int offline_on = 2356;
    int larger = 4 ;
    int NumM = 11 ;
    int NumF = 11 ;
    online(
            fs, R_DELAY, item,
            Qm, Wm, Qf, Wf,
            Semf, Sem, Sef, qrsM, qrsf,offline_on,mhr,fhr,
            larger,ontime,
            NumM,NumF);
#endif
#if 0 // test offline
    // offline 1714047107182
    string cache_dir = concat_path(get_current_process_path(),4 ,"..","live","cache","offline") ;
    string timestamp_ms = "1714047107182" ; // only
    string offline_file_name = timestamp_ms.append(".offline.txt") ;
    string offline_file_path = concat_path(cache_dir,1,offline_file_name.c_str()) ;
    int row = 0 ;
    int col = 0 ;
    get_matrix_file_row_col(offline_file_path, row, col) ;
    DEBUG(
            " file path:" << offline_file_path
            <<
            " row:" << row
            <<
            " col:" << col
            ) ;
    MatrixXf data_set ;
    file_input1(offline_file_path.c_str(), data_set,row,col) ;
    int num_m=0,num_f=0;
    int numbers_of_channels = CHANNELS ;
    MatrixXf wm,wf,Qm(numbers_of_channels*(2*R_DELAY+1),numbers_of_channels*(2*R_DELAY+1)),Qf(numbers_of_channels*(2*R_DELAY+1),numbers_of_channels*(2*R_DELAY+1));
    int offline_err = 0;
    float larger = 0;
    double offtime = 0;
    int fs = FS ;
    offline(fs, R_DELAY, data_set, Qm, wm, Qf, wf,offline_err,larger,offtime,num_m,num_f);
    return ;
#endif
#if 0// this is simulation
    string data_folder = "/sdcard/Android/data/com.flexmatrix.emg.fetalheart/files/emg/data" ;
    DIR *p_dataset_dir ;
    if ( (p_dataset_dir = opendir(data_folder.c_str())) == nullptr){
        DEBUG("open folder < " <<  data_folder << " > failed" ) ;
        return  ;
    }
    struct dirent *p_dirent ;
    struct stat s_buf;
    while (nullptr != (p_dirent = readdir(p_dataset_dir))){
        string folder_path = concat_path(data_folder, 1,p_dirent->d_name) ;
        stat(folder_path.c_str(), &s_buf) ;
        /*判断是否目录*/
        if(S_ISDIR(s_buf.st_mode))
        {
            string dataset_path = concat_path(folder_path, 2,"filter","default") ;
            simulation_filter_file_in_android(dataset_path) ;
            DEBUG( folder_path << " is folder") ;

        }else{
            DEBUG( folder_path << " is not folder") ;
        }
    }

    closedir(p_dataset_dir) ;
#endif
}

extern "C"{
    JNIEXPORT void JNICALL Java_com_flexmatrix_emg_fetalheart_algroithm_Algorithm_test(JNIEnv *env, jclass thiz){
        std::cout.rdbuf(new AndroidBuf);
        test() ;
    }

    JNIEXPORT void JNICALL Java_com_flexmatrix_emg_fetalheart_algroithm_Algorithm_runLiveThread(
            JNIEnv *env, jclass thiz
    ){
        std::cout.rdbuf(new AndroidBuf);
        DEBUG("test") ;
        android_live_worker.setTrainingParameterQueue(&android_training_parameters_queue) ;
        android_live_worker.setLiveDataQueue(&android_live_data_queue) ;
        android_live_worker.start() ;
    }

    JNIEXPORT void JNICALL Java_com_flexmatrix_emg_fetalheart_algroithm_Algorithm_runTrainingThread(
        JNIEnv *env, jclass thiz
    ){
        std::cout.rdbuf(new AndroidBuf);
        android_training_worker.setTrainingDataQueue(&android_training_data_queue) ;
        android_training_worker.setTrainingParameterQueue(&android_training_parameters_queue) ;
        android_training_worker.start() ;
    }

    JNIEXPORT void JNICALL Java_com_flexmatrix_emg_fetalheart_algroithm_Algorithm_runSpikeThread(
        JNIEnv *env, jclass thiz
    ){
        std::cout.rdbuf(new AndroidBuf);
        android_spike_remove_worker.setLiveDataQueue(&android_live_data_queue) ;
        android_spike_remove_worker.setTrainingDataQueue(&android_training_data_queue) ;
        android_spike_remove_worker.setSpikeDataQueue(&android_spike_data_queue) ;
        android_spike_remove_worker.start() ;
    }

    JNIEXPORT void JNICALL Java_com_flexmatrix_emg_fetalheart_algroithm_Algorithm_init(
            JNIEnv *env, jclass thiz
            ){
        std::cout.rdbuf(new AndroidBuf);
        android_spike_remove_worker.setLiveDataQueue(&android_live_data_queue) ;
        android_spike_remove_worker.setTrainingDataQueue(&android_training_data_queue) ;
        android_spike_remove_worker.setSpikeDataQueue(&android_spike_data_queue) ;

        android_training_worker.setTrainingDataQueue(&android_training_data_queue) ;
        android_training_worker.setTrainingParameterQueue(&android_training_parameters_queue) ;

        android_live_worker.setTrainingParameterQueue(&android_training_parameters_queue) ;
        android_live_worker.setLiveDataQueue(&android_live_data_queue) ;

        android_spike_remove_worker.start() ;
        android_training_worker.start() ;
        android_live_worker.start() ;
    }

    JNIEXPORT void JNICALL
    Java_com_flexmatrix_emg_fetalheart_algroithm_Algorithm_write(JNIEnv *env, jclass clazz, jint ch,
                                                             jfloat f) {
        android_emg_data.write(ch, f) ;
    }

    JNIEXPORT void JNICALL
    Java_com_flexmatrix_emg_fetalheart_algroithm_Algorithm_isFullAndRun(JNIEnv *env, jclass clazz) {
        std::cout.rdbuf(new AndroidBuf);
        if (!android_emg_data.is_full()){
            return ;
        }
        int size = android_emg_data.getSingleChannelSize() ;
        MatrixXf ECG( size, CHANNELS);
        for (int m = 0; m < size; ++m) {
            for (int n = 0; n < android_emg_data.getChannels(); ++n) {
                float f = android_emg_data.get(n,m) ;
                ECG(m,n) = f ;
            }
        }
        WorkData item ;
        item.setData(ECG) ;
//            while (android_training_worker.isTrainingDone()){
//
//            }
        android_spike_data_queue.push(item) ;
        android_emg_data.reset() ;
    }
}


#include "constant.h"

extern "C"
JNIEXPORT void JNICALL
Java_com_flexmatrix_emg_fetalheart_algroithm_Algorithm_runOnLocal(JNIEnv *env, jclass clazz) {
    std::cout.rdbuf(new AndroidBuf);
    test() ;
#if 0
    MatrixXf ECG,Qm,Qf,wm,wf,Semf,Sem,Sef;
    MatrixXi qrsM,qrsf;
    int offline_on=0,offline_err=0;
    float larger=0;
    double ontime = 0,offtime=0;
    int num_m=0,num_f=0;
    const char *loadpath="C:\\Users\\syf\\Desktop\\2024_04_08_15_22_21_offline.txt";
    file_input1(loadpath,ECG,3003,16);
    int fs = 200 ;
    offline(fs, R_DELAY, ECG, Qm, wm, Qf, wf,offline_err,larger,offtime,num_m,num_f);
#endif
}
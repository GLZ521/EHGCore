//
// Created by JasonChen on 2023/12/15.
//
#include <simulation.h>
#include "live_worker.h"
#include "spike_remove_worker.h"
#include "training_worker.h"

using namespace std ;
using namespace Eigen;
#ifdef ANDROID
#define PARSE_DATASET_FOLDER
#endif
#define PARSE_DATASET_FOLDER
#define SIMULATION_ANDROID
#ifdef  SIMULATION_ANDROID
BlockingQueue<WorkData> training_data_queue ;
BlockingQueue<WorkData> live_data_queue ;
BlockingQueue<WorkData> spike_data_queue ;
BlockingQueue<TrainingParameter> training_parameters_queue ;
LiveWorker live_worker ;
SpikeRemoveWorker spike_remove_worker ;
TrainingWorker training_worker ;
#else
//#define CONTINUE_TRAIN    // if it is turned on ,it will train every once in a while
BlockingQueue<WorkData> training_data_queue ;
BlockingQueue<WorkData> live_data_queue ;
BlockingQueue<TrainingParameter> training_parameters_queue ;
std::atomic<bool> is_training_done ;
MatrixXf training_data_set =  MatrixXf::Zero(0,0);
int training_sample_size = 0 ;
int train_times = 0 ;
TrainingParameter live_parameter ;
#endif
int windows_number = 0 ;

/**
 * 模拟解析解析后的文件
 */
#ifdef PARSE_DATASET_FOLDER
void simulation_filter_file(string dataset_path)
#else
void simulation_filter_file()
#endif
{
    //将文件中的数据解析后放到内存依便后续使用
    vector<vector<float>> emg_values ;
    for (int i = 0; i < CHANNELS; ++i) {
        vector<float> c  ;
        emg_values.push_back(c) ;
    }
#ifdef ANDROID
    #ifdef PARSE_DATASET_FOLDER
    #else
    string dataset_path = "/sdcard/Android/data/com.flexmatrix.emg.fetalheart/files/emg/data/filter/default" ;
    #endif
#else
    string current_process_path = get_current_process_path() ;
    string dataset_path = concat_path(current_process_path, 4,"..", "data","filter","default") ;
#endif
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
#ifdef  SIMULATION_ANDROID
            WorkData item ;
            item.setData(ECG) ;
            item.setWin(windows_number) ;
//            cout << "windows:" << windows_number << endl ;
//            while (!training_worker.isTrainingDone()){
//
//            }
            spike_data_queue.push(item) ;
#else
            while (!is_training_done.load()){}
            int fs = FS ;
            int offline_on ;
            double start = clock() ;
            MatrixXf X    =   FecgImpArtCanc(ECG,fs,offline_on);//尖峰 耗时。//中间线程。online 可行。offline有问题
            cout << __FILE_NAME__ << "<" << __FUNCTION__ << ":" << __LINE__ << ">" << (clock() - start)/CLOCKS_PER_SEC<<endl ;
            WorkData item ;
            item.setData(X) ;
            item.setWin(windows_number) ;
            training_data_queue.push(item) ;
            live_data_queue.push(item) ;

#endif
            windows_number++ ;
            emg_data.reset() ;
        }
    }
}

void simulation_raw_file() {
    string current_process_path = get_current_process_path();
    //将文件中的数据解析后放到内存依便后续使用
    vector<vector<float>> emg_values;
    for (int i = 0; i < CHANNELS; ++i) {
        vector<float> c;
        emg_values.push_back(c);
    }
    string dataset_path = concat_path(current_process_path, 4, "..", "data", "raw", "default");
    bool is_filter = false;
    parse_dataset(dataset_path, is_filter, emg_values, CHANNELS, START_CHANNEL, IMU_CHANNEL_ID);

    /**
     * 这是一个缓存，存储的是CHANNEL*（FILTER_SIZE*1.5)的矩阵，可以对这个矩阵做内部做加减乘除的操作
     * 16*n 25,100
     */
    DeviceRawData deviceRawData(CHANNELS);
    const int point_size_in_single_package = 3;
    int point_size = emg_values[0].size();
    EmgData emg_data(CHANNELS, WINDOW_SIZE, WINDOW_STEP) ;

    for (int i = 0; i < point_size; ++i) { // 基本上没有的，模拟实时处理。5ms 从设备一个通道那边传过来16*3个点
        // 模拟实际情况，按照一个通道一次写入一个点模拟。
        // 模拟实时填充设备缓冲池
        for (int j = 0; j < CHANNELS; ++j) {
            float point = emg_values[j].at(i);
            deviceRawData.write(j, point);
        }
        // 模拟实时情况，即当解析完一个包的情况
        if (0 != i % point_size_in_single_package) continue;
        // 开始滤波
        for (int j = 0; j < CHANNELS; ++j) { //按照当前通道 ，针对某一个通道处理
            auto *dest = new double[point_size_in_single_package]();
            // 调用每个通道的滤波函数
            deviceRawData.filter(j, point_size_in_single_package, dest);
            // 将滤波后的数据填充到，CHANNELs中的缓存中
            for (int k1 = 0; k1 < point_size_in_single_package; ++k1) {
                emg_data.write(j, dest[k1]);
            }
            delete[] dest;
        }

        /**
         * emg_data 存放的是CHANNEL*WINDOWS的矩阵，其中一行是某个通道的数据
         */

        // 判断窗口是否已满
        if (emg_data.is_full()){
            // 根据步长重置
            int size = emg_data.getSingleChannelSize() ;
            MatrixXf ECG( size, CHANNELS);
            for (int m = 0; m < size; ++m) {
                for (int n = 0; n < emg_data.getChannels(); ++n) {
                    float f = emg_data.get(n,m) ;
                    ECG(m,n) = f ;
                }
            }
#ifdef  SIMULATION_ANDROID
            WorkData item ;
            item.setData(ECG) ;
            item.setWin(windows_number) ;
            while (training_worker.isTrainingDone()){

            }
            spike_data_queue.push(item) ;
#else
            int fs = FS ;
            int offline_on ;
            double start = clock() ;
            MatrixXf X    =   FecgImpArtCanc(ECG,fs,offline_on);
            cout << __FILE_NAME__ << "<" << __FUNCTION__ << ":" << __LINE__ << ">" << (clock() - start)/CLOCKS_PER_SEC<<endl ;
            WorkData item ;
            item.setData(X) ;
            item.setWin(windows_number) ;
            training_data_queue.push(item) ;
            live_data_queue.push(item) ;
            windows_number++ ;
#endif
            windows_number++ ;
        }
    }
}

#ifdef  SIMULATION_ANDROID
#else
void training_helper_worker(MatrixXf data_set){

    int num_m=0,num_f=0;
    MatrixXf wm,wf,Qm(CHANNELS*(2*R_DELAY+1),CHANNELS*(2*R_DELAY+1)),Qf(CHANNELS*(2*R_DELAY+1),CHANNELS*(2*R_DELAY+1));
    int offline_err = 0;
    float larger = 0;
    double offtime = 0;
    int fs = FS ;
    is_training_done.store(false) ;
    offline(fs, R_DELAY, data_set, Qm, wm, Qf, wf,offline_err,larger,offtime,num_m,num_f);
    is_training_done.store(true) ;
    ///判断离线参数是否含有nan或是否全0
    if(offline_err||(Qm.array().isNaN().any())||(wm.array().isNaN().any())||(Qf.array().isNaN().any())||(wf.array().isNaN().any())||(!Qm.any())||(!Qf.any())||(!wm.any())||(!wf.any())){
        //offline failed
        cout << "*********************offline error*********************" << endl ;
    }else {
        TrainingParameter parameter ;
        parameter.setWm(wm) ;
        parameter.setWf(wf) ;
        parameter.setQm(Qm) ;
        parameter.setQf(Qf) ;
        parameter.setLarger(larger) ;
        parameter.setNumF(num_f) ;
        parameter.setNumM(num_m) ;
        training_parameters_queue.push(parameter);
        if (parameter.is_valid()){
            cout << "parameter.is_valid()" << endl ;
        }
        cout << "*********************offline success*********************" << endl ;
    }

}

void training_main_worker(){
    while(true){
        /*
         * 1. 通过队列获取数据。 -> 阻塞获取
         * 2. 收集数据
         * 3. 根据数据生成参数
         * 4. 生成后的参数通过队列推送出去
         */
        WorkData work_data = training_data_queue.pop() ;
        MatrixXf training_data_item = work_data.getData() ;
        if (!training_data_item.any()){
            continue;
        }
        if (!is_training_done.load()){
            continue;
        }
#ifndef CONTINUE_TRAIN
        if (train_times > 0){
            continue;
        }
#endif
        int single_channel_size = training_data_item.rows() ;
        training_data_set.conservativeResize(training_sample_size + single_channel_size, CHANNELS) ;
        training_data_set.block(training_sample_size,0,single_channel_size,CHANNELS) = training_data_item ;
        training_sample_size += single_channel_size  ;
        if (training_sample_size >=OFF_WINDOW_SIZE_K){
            // 开始训练
            MatrixXf data_set = training_data_set;
            std::thread training_helper_job(training_helper_worker,data_set) ;
            training_helper_job.detach() ;
            train_times++ ;
            training_sample_size = 0 ;
            training_data_set = MatrixXf::Zero(0,0);
        }
    }
}

void live_worker(){
    while (true){
        WorkData work_data = live_data_queue.pop() ;
        MatrixXf item = work_data.getData() ;
        if (!training_parameters_queue.empty()){
            cout << "training_parameters_queue not empty()" << endl ;
            TrainingParameter parameter = training_parameters_queue.pop() ;
            live_parameter.setQf(parameter.getQf()) ;
            live_parameter.setWm(parameter.getWm()) ;
            live_parameter.setQm(parameter.getQm()) ;
            live_parameter.setWf(parameter.getWf()) ;
            live_parameter.setLarger(parameter.getLarger()) ;
            live_parameter.setNumF(parameter.getNumF()) ;
            live_parameter.setNumM(parameter.getNumM()) ;
//            live_parameter = parameter ;
        }else{
            cout << "training_parameters_queue empty()" << endl ;
        }
//        cout << "wm ----> "<<live_parameter.getWm().any() << endl ;
        if (!live_parameter.is_valid()){
            cout << "live_parameter.is_invalid()" << endl ;
            continue;
        }
        cout << "------>>>>> live_parameter.is_valid()" << endl ;
        cout << "online begin" << endl ;
        int fs = FS ;
        ///母亲、胎儿和混合心电信号的步长输出
        ///混合心电信号的窗长输出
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
        int mhr, fhr;
        double ontime = 0;
        int offline_on ;
        online(
                fs, R_DELAY, item,
                live_parameter.getQm(), live_parameter.getWm(), live_parameter.getQf(), live_parameter.getWf(),
                Semf, Sem, Sef, qrsM, qrsf,offline_on,mhr,fhr,
                live_parameter.getLarger(),ontime,
                live_parameter.getNumM(),live_parameter.getNumF());
    }
}
#endif

void simulation(){
    MatrixXf a(4,3)  ;
    a << 1,2,3,
        4,5,6,
        7,18,9,
        1,1,1
        ;
    DEBUG(a.maxCoeff()) ;
//    DEBUG(a.transpose()) ;
//    MatrixXf b(3,1) ;
//    b << 1,1,1;
//
//    MatrixXf c = a* b ;
//    DEBUG(
//            "a.rows:" << a.rows() << endl <<
//                      "a:" << a.transpose() << endl <<
//                      "b.rows:" << b.rows() << endl <<
//                      "b:" << b << endl <<
//                      "c.rows:" << c.rows() << endl <<
//                      "c:" << c << endl
//    ) ;
//    DEBUG(c) ;

//    exit(0) ;
#ifdef  SIMULATION_ANDROID
    spike_remove_worker.setLiveDataQueue(&live_data_queue) ;
    spike_remove_worker.setTrainingDataQueue(&training_data_queue) ;
    spike_remove_worker.setSpikeDataQueue(&spike_data_queue) ;

    training_worker.setTrainingDataQueue(&training_data_queue) ;
    training_worker.setTrainingParameterQueue(&training_parameters_queue) ;

    live_worker.setTrainingParameterQueue(&training_parameters_queue) ;
    live_worker.setLiveDataQueue(&live_data_queue) ;

    spike_remove_worker.start() ;
    training_worker.start() ;
    live_worker.start() ;
    #ifdef PARSE_DATASET_FOLDER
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
            simulation_filter_file(dataset_path) ;
            DEBUG( folder_path << " is folder") ;

        }else{
            DEBUG( folder_path << " is not folder") ;
        }
    }

    closedir(p_dataset_dir) ;
    #else
        simulation_filter_file() ;
    #endif
    #ifndef ANDROID
    while (true){} ;
    #endif

#else
    std::thread training_job_worker(training_main_worker) ;
    std::thread live_job_worker(live_worker) ;
    is_training_done.store(true) ;
    simulation_filter_file() ;
    training_job_worker.join() ;
    live_job_worker.join() ;
#endif
}



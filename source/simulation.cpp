//
// Created by JasonChen on 2023/12/15.
//
#include <simulation.h>
using namespace std ;
using namespace Eigen;

#define ENABLE_PARSE_FILTER

//#define FS (200)

void process_window(EmgData &emg_data) ;

void simulation(){
    string current_process_path = get_current_process_path() ;
    //将文件中的数据解析后放到内存依便后续使用
    vector<vector<float>> emg_values ;
    for (int i = 0; i < CHANNELS; ++i) {
        vector<float> c  ;
        emg_values.push_back(c) ;
    }
#ifdef ENABLE_PARSE_FILTER
    string dataset_path = concat_path(current_process_path, 4,"..", "data","filter","default") ;
    bool is_filter = true ;
#else
    string dataset_path = concat_path(current_process_path, 4,"..", "data","raw","default") ;
    bool is_filter = false ;
#endif
    parse_dataset(dataset_path,is_filter,emg_values ,CHANNELS, START_CHANNEL, IMU_CHANNEL_ID) ;
    int point_size = emg_values[0].size() ;
#ifdef SIMULATION_LOG_ON
    cout<<"point_size:"<<point_size<<endl;
#endif
    // 分离数据，模拟实际使用情况。存储CHANNELS的数据
    EmgData emg_data(CHANNELS, WINDOW_SIZE, WINDOW_STEP) ;
    MatrixXf Qm(CHANNELS,CHANNELS),wm(CHANNELS,CHANNELS),Qf(CHANNELS*(2*R_DELAY+1),CHANNELS*(2*R_DELAY+1)),wf(CHANNELS*(2*R_DELAY+1),CHANNELS*(2*R_DELAY+1));
    int offline_row_size = WINDOW_SIZE * 1 ;
    MatrixXf offline_ecg( offline_row_size, CHANNELS);
    MatrixXf  Sem_step, Sef_step, Semf_step;
    MatrixXi  RRm, RRf;
    // 遍历当前的的点数量
    bool online_on = false ;
    /// offline中报错
    int offline_err = 0;
    ///初始化频率为FS，因后续fs会改变，因此这里需要重新初始化
    int fs = FS;
    ///初始化数据放大倍数larger
    float larger = 0;
    for (int i = 0; i < point_size; ++i) {
        // 模拟实际情况，按照一个通道一次写入一个点模拟。
        for (int j = 0; j < CHANNELS; ++j) {
            float point = emg_values[j].at(i);
            if (i < offline_row_size) {
                offline_ecg(i, j) = point;
//                if (i == offline_row_size - 1 && j == CHANNELS-1){
                if (i == offline_row_size - 1){
#ifdef SIMULATION_LOG_ON
                    cout<<"i:"<<i<<endl;
                    cout<<"j:"<<j<<endl;
                    cout<<"offline_ecg.size:"<<offline_ecg.rows()<<"*"<<offline_ecg.cols()<<endl;
                    char * loadpath = "F:\\1.txt";
                    cout<<"file_output begin"<<endl;
                    file_output(loadpath,offline_ecg);
                    cout<<"file_output is right"<<endl;
#endif
                    offline(fs, R_DELAY, offline_ecg, Qm, wm, Qf, wf,offline_err,larger);
                    online_on = true ;
                }
            }else {
                emg_data.write(j, point);
            }
        }
        if (!online_on){
            continue;
        }
        // 判断窗口是否已满
        if (emg_data.is_full()){
            // 处理窗口中的数据，窗口的数据是根据步长和窗长来的，
            // 比如emg_values中单个通道的数据为1000点，窗长为100，步长为10，那么窗口的数据依次为
            // 1. 1～100范围的点
            // 2. 10～110范围的点
            // 3. 20~120范围的点
//            process_window(emg_data);
            // 数据向前移动 "步长"。
            emg_data.reset() ;
        }
    }
}


/**
 * 处理缓存中的数据，
 * @param emg_data 存放的是m*n的数据，其中m为通道数，n是窗口的大小
 */
void process_window(EmgData &emg_data){
    /// offline中报错
    int offline_err = 0;
    MatrixXf  Sem_step, Sef_step, Semf_step;
    MatrixXi  RRm, RRf;
    int mhr, fhr;
    MatrixXf Qm(CHANNELS,CHANNELS),wm(CHANNELS,CHANNELS),Qf(CHANNELS*(2*R_DELAY+1),CHANNELS*(2*R_DELAY+1)),wf(CHANNELS*(2*R_DELAY+1),CHANNELS*(2*R_DELAY+1));
    // 按照通道数来遍历得到缓存
    int size = emg_data.getSingleChannelSize() ;
    MatrixXf ECG( size, CHANNELS);
    std::string  content ;
    for (int m = 0; m < size; ++m) {
        content.append("\r\n") ;
        for (int n = 0; n < emg_data.getChannels(); ++n) {
            float f = emg_data.get(n,m) ;
            ECG(m,n) = f ;
            content.append(std::to_string(f)).append(",") ;
        }
    }
    cout << content << endl ;
    ///初始化频率为FS，因后续fs会改变，因此这里需要重新初始化
    int fs = FS;
    ///初始化数据放大倍数larger
    float larger = 0;
    offline(fs, R_DELAY, ECG, Qm, wm, Qf, wf,offline_err,larger);
}
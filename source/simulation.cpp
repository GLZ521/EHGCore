//
// Created by JasonChen on 2023/12/15.
//
#include <simulation.h>
using namespace std ;
using namespace Eigen;

#define ENABLE_PARSE_FILTER

//#define FS (200)

/**
 * 处理缓存中的数据，
 * @param emg_data 存放的是m*n的数据，其中m为通道数，n是窗口的大小
 */
/**
 * 处理缓存中的数据，
 * @param emg_data 存放的是m*n的数据，其中m为通道数，n是窗口的大小
 */
bool process_window(EmgData &emg_data,
                    MatrixXf &Qm,MatrixXf &wm, MatrixXf &Qf, MatrixXf &wf
        ,
                    MatrixXf &Semf,MatrixXf &Sem,MatrixXf &Sef,MatrixXi &qrsM, MatrixXi &qrsf
        ,
                    MatrixXf &Sem_step, MatrixXf &Sef_step, MatrixXf &Semf_step
){
    /// offline中报错
//    int offline_err = 0;
    int mhr, fhr;
    // 按照通道数来遍历得到缓存
    int size = emg_data.getSingleChannelSize() ;
    cout << "size: " << size << endl ;
    MatrixXf ECG( size, CHANNELS);
//    std::string  content ;
    for (int m = 0; m < size; ++m) {
//        content.append("\r\n") ;
        for (int n = 0; n < emg_data.getChannels(); ++n) {
            float f = emg_data.get(n,m) ;
            ECG(m,n) = f ;
//            content.append(std::to_string(f)).append(",") ;
        }
    }
//    cout << content << endl ;
    ///初始化频率为FS，因后续fs会改变，因此这里需要重新初始化
    int fs = FS;
    ///初始化数据放大倍数larger
    float larger = 0;
    int offline_on,num_m,num_f ;
    double ontime = 0;
    ///母亲和胎儿的RR曲线
    MatrixXi RRm,RRf;
    MatrixXf ar_m,ar_f;
    online(fs, R_DELAY, ECG, Qm, wm, Qf, wf, Semf, Sem, Sef, qrsM, qrsf,offline_on,mhr,fhr,larger,ontime,num_m,num_f,RRm,RRf,ar_m,ar_f);
    return offline_on != 1 ;
}

/**
 * 模拟解析解析后的文件
 */
void simulation_filter_file(){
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
    ///混合心电信号的窗长输出
    MatrixXf Semf = MatrixXf::Zero(WINDOW_SIZE,1);
    ///母亲心电信号的窗长输出
    MatrixXf Sem  = MatrixXf::Zero(WINDOW_SIZE*INTER,1);
    ///胎儿心电信号的窗长输出
    MatrixXf Sef  = MatrixXf::Zero(WINDOW_SIZE*INTER,1);
    ///母亲QRS波所在位置
    MatrixXi qrsM = MatrixXi::Zero(1,1);
    ///胎儿QRS波所在位置
    MatrixXi qrsf = MatrixXi::Zero(1,1);
    MatrixXf Sem_step, Sef_step, Semf_step;
    // 分离数据，模拟实际使用情况。存储CHANNELS的数据
    EmgData emg_data(CHANNELS, WINDOW_SIZE, WINDOW_STEP) ;
    MatrixXf Qm(CHANNELS,CHANNELS),wm(CHANNELS,CHANNELS),Qf(CHANNELS*(2*R_DELAY+1),CHANNELS*(2*R_DELAY+1)),wf(CHANNELS*(2*R_DELAY+1),CHANNELS*(2*R_DELAY+1));
    int offline_row_size = WINDOW_SIZE * 1 ;
    MatrixXf offline_ecg( offline_row_size, CHANNELS);
    MatrixXi  RRm, RRf;
    // 遍历当前的的点数量
    bool online_on = false ;
    /// offline中报错
    int offline_err = 0;
    ///初始化频率为FS，因后续fs会改变，因此这里需要重新初始化
    int fs = FS;
    int num_m,num_f;
    ///初始化数据放大倍数larger
    float larger = 0;
    int offline_last_index = offline_row_size ;
    int offline_begin_index = 0 ;
    for (int i = 0; i < point_size; ++i) {
        // 模拟实际情况，按照一个通道一次写入一个点模拟。
        for (int j = 0; j < CHANNELS; ++j) {
            float point = emg_values[j].at(i);
            if (i < offline_last_index) {
                offline_ecg(i-offline_begin_index, j) = point;
            }else {
                emg_data.write(j, point);
            }
        }

        if (i == offline_last_index - 1){
            cout << "offline cal" << endl ;
            double offtime = 0;
            offline(fs, R_DELAY, offline_ecg, Qm, wm, Qf, wf,offline_err,larger,offtime,num_m,num_f);
            if(offline_err||(Qm.array().isNaN().any())||(wm.array().isNaN().any())||(Qf.array().isNaN().any())||(wf.array().isNaN().any())||(!Qm.any())||(!Qf.any())||(!wm.any())||(!wf.any())){
                // offline have some issue.
                offline_err = 0;
//                MatrixXf temp = offline_ecg;
//                const int old_row = offline_row_size ;
//                offline_row_size += offline_row_size ;
                offline_ecg.setZero() ;
//                offline_ecg.block(0,0,old_row, CHANNELS) = temp ;
                offline_begin_index = i+1 ;
                offline_last_index = i+ offline_row_size+1 ;
                continue;
            }

            online_on = true ;
        }

        if (!online_on){
            continue;
        }
        // 判断窗口是否已满
        if (emg_data.is_full()){
            cout << "online cal" << endl ;
            // 处理窗口中的数据，窗口的数据是根据步长和窗长来的，
            // 比如emg_values中单个通道的数据为1000点，窗长为100，步长为10，那么窗口的数据依次为
            // 1. 1～100范围的点
            // 2. 10～110范围的点
            // 3. 20~120范围的点
//            process_window(emg_data);
            // 数据向前移动 "步长"。
            if(!process_window(emg_data,
                               Qm,wm,Qf, wf,
                               Semf, Sem,Sef,qrsM,qrsf,
                               Sem_step, Sef_step, Semf_step
            ) ){
                online_on = false ;
                offline_ecg.setZero() ;
//                cout << offline_ecg << endl ;
                offline_err = 0;
                offline_begin_index = i+1 ;
                offline_last_index = i+ offline_row_size+1 ;
                emg_data.clear() ;
                continue;
            }



            ///对心电波形，取步长内的数据
            ///注意此处，如果online里用了插值函数，即对数据进行扩展，则频率为采样频率的两倍，时间轴需注意
            ////这里如果offline一直报错，将导致max(len-last_len,WINDOW_SIZE)中可能只能取到WINDOW_SIZE长度
            ////例如中间连续offline报错，数据将一直后移
            ///此次数据段长度
//            data_step = min(len-last_len,WINDOW_SIZE);
//            Sem_step = Sem.bottomRows(data_step * INTER);
//            Sef_step = Sef.bottomRows(data_step * INTER);
//            Semf_step = Semf.bottomRows(data_step);
//            Ecg_m.middleRows(last_len * INTER ,data_step * INTER) = Sem_step;
//            Ecg_f.middleRows(last_len * INTER ,data_step * INTER) = Sef_step;
//            Ecg_mf.middleRows(last_len,data_step) = Semf_step;
//            cout<<"第 "<<last_len<<" 到 "<<len<<"长度中：："<<endl;
//            cout<<"母亲心率：："<<mhr<<endl;
//            cout<<"胎儿心率：："<<fhr<<endl;
//            if(show_QRS){
//                cout<<"母亲QRS位置：："<<qrsM.array()+last_len<<endl;
//                cout<<"胎儿QRS位置：："<<qrsf.array()+last_len<<endl;
//            }
            qrsM.resize(0,0);
            qrsf.resize(0,0);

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
    EmgData matrix_emg_data(CHANNELS, WINDOW_SIZE, WINDOW_STEP) ;
    /**
     * XXX: 用于验证算法的有效性
     * FIXME: 应该被移除
     * */
    MatrixXi matrix_ecg_for_verify(0,CHANNELS);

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
        double start = clock() ;
        for (int j = 0; j < CHANNELS; ++j) {
            auto *dest = new double[point_size_in_single_package]();
            // 调用每个通道的滤波函数
            deviceRawData.filter(j, point_size_in_single_package, dest);
            // FIXME: 这个循环用于缓存处理的窗口数据，便于做结果校验，后续需要移除
            for (int k1 = 0; k1 < point_size_in_single_package; ++k1) {
                matrix_emg_data.write(j,dest[k1]) ;
            }
            // TODO: 待实现 去除尖峰滤波

            // TODO: 待实现 低通滤波
            // TODO: 待实现 陷波滤波函数
            // TODO,FIXME: 混合信号ICA独立分析是否能否在这里分散处理
            // TODO,FIXME: 插值处理能否在这里处理

            // 将滤波后的数据填充到，CHANNELs中的缓存中
            for (int k1 = 0; k1 < point_size_in_single_package; ++k1) {

                deviceRawData.remove_peak_noise(j,dest[k1]) ;
//                double cost = clock() - start ;
//                ( (double)clock() - start ) / CLOCKS_PER_SEC

                emg_data.write(j, dest[k1]);
            }
            delete[] dest;
        }
//        cout << "current point size: " << i << " " << (clock() - start)*1000/CLOCKS_PER_SEC << endl;

        /**
         * emg_data 存放的是CHANNEL*WINDOWS的矩阵，其中一行是某个通道的数据
         */

        // 判断窗口是否已满
        if (emg_data.is_full()){
            // 根据步长重置
            // FIXME: 依据窗口数据，做结果对比，后续需要移除此部分代码
            int size = matrix_emg_data.getSingleChannelSize() ;
            MatrixXf ECG( size, CHANNELS);
            for (int m = 0; m < size; ++m) {
                for (int n = 0; n < emg_data.getChannels(); ++n) {
                    float f = emg_data.get(n,m) ;
                    ECG(m,n) = f ;
                }
            }
            // TODO,FIXME：1.依据ECG数据基础，去除尖峰滤波
            // TODO,FIXME：2. 走低通滤波函数
            // TODO,FIXME: 3. 走陷波滤波函数
            // TODO,FIXME: 4. 混合信号ICA...
            // TODO,FIXME: 5. 其他offline/online公共部分的函数

            emg_data.reset() ;

            start = clock() ;
            //FIXME： 通过matrix_emg_data 转成matrix eiden。送进去offline做计算。两个结果对比
            matrix_emg_data.reset() ;
        }
    }
}

void simulation(){
//    simulation_filter_file() ;
    simulation_raw_file() ;
}



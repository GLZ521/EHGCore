//
// Created by JasonChen on 2023/12/15.
//
#include <simulation.h>
using namespace std ;
using namespace Eigen;

//#define ENABLE_PARSE_FILTER

#define FS (200)

void process_window(EmgData &emg_data
        , MatrixXf &Qm, MatrixXf &wm,MatrixXf &Qf,MatrixXf &wf
        ,MatrixXf  &Semf, MatrixXf &Sem, MatrixXf &Sef
        ,MatrixXi &qrsM,MatrixXi  &qrsf
) ;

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
    // 分离数据，模拟实际使用情况。存储CHANNELS的数据
    EmgData emg_data(CHANNELS, WINDOW_SIZE, WINDOW_STEP) ;
    MatrixXf Qm(CHANNELS,CHANNELS),wm(CHANNELS,CHANNELS),Qf(CHANNELS*(2*R_DELAY+1),CHANNELS*(2*R_DELAY+1)),wf(CHANNELS*(2*R_DELAY+1),CHANNELS*(2*R_DELAY+1));
    int offline_row_size = WINDOW_SIZE * 1 ;
    MatrixXf offline_ecg( offline_row_size, CHANNELS);
    MatrixXf  Sem_step, Sef_step, Semf_step;
    MatrixXi  RRm, RRf;

    MatrixXf Semf(WINDOW_SIZE,1),Sem(WINDOW_SIZE*INTER,1), Sef(WINDOW_SIZE*INTER,1);
    MatrixXi qrsM, qrsf;
    // 遍历当前的的点数量
    // 模拟缓冲区，用来缓冲设备传过来的原始数据，并进行滤波。
    // 内部每个通道使用 FILTER_DATA_CACHE_SIZE*1.5循环数组来存储原始数据。
    // 其中FILTER_DATA_CACHE_SIZE为用于参与滤波最小的点数，
    // point_size_in_single_package为滤波的数据大小，放在循环数组中最后的位置。循环数组中其余数据皆为历史数据
#ifdef ENABLE_PARSE_FILTER
#else
    DeviceRawData deviceRawData(CHANNELS);
    // 模拟每包中每个通道含的点数量
    const int point_size_in_single_package = 3;
    int offline_row_index = 0 ;
#endif
    bool online_on = false ;

    for (int i = 0; i < point_size; ++i) {
#ifdef ENABLE_PARSE_FILTER
        for (int j = 0; j < CHANNELS; ++j) {
            float point = emg_values[j].at(i);
            if (i < offline_row_size) {
                offline_ecg(i, j) = point;
                if ( (i == offline_row_size - 1)  && (j == CHANNELS-1)){
                    offline(FS, R_DELAY, offline_ecg, Qm, wm, Qf, wf);
                    online_on = true ;
                }
            }else {
                emg_data.write(j, point);
            }
        }
#else
        // 模拟实际情况，按照一个通道一次写入一个点模拟。
        // 模拟实时填充设备缓冲池
        for (int j = 0; j < CHANNELS; ++j) {
            float point = emg_values[j].at(i);
            deviceRawData.write(j, point);
        }
        // 模拟实时情况，即当解析完一个包的情况
        if (0 != i % point_size_in_single_package) continue;

        // 开始滤波
        for (int j = 0; j < CHANNELS; ++j) {
            auto *dest = new double[point_size_in_single_package]();
            // 调用每个通道的滤波函数
            deviceRawData.filter(j, point_size_in_single_package, dest);
            // 将滤波后的数据填充到，CHANNELs中的缓存中
            for (int k1 = 0; k1 < point_size_in_single_package; ++k1) {
                int index = offline_row_index + k1 ;
                if (index < offline_row_size) {
                    offline_ecg(index, j) = dest[k1];
                    if ((index >= offline_row_size - 1) && (j == CHANNELS-1)){
                        offline(FS, R_DELAY, offline_ecg, Qm, wm, Qf, wf);
                        online_on = true ;
                    }
                }else {
                    emg_data.write(j, dest[k1]);
                }
            }
            delete[] dest;
        }
        offline_row_index+=point_size_in_single_package ;
#endif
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
            process_window(emg_data
            ,Qm,wm, Qf, wf
            ,Semf, Sem, Sef,
            qrsM,qrsf
            );
            // 数据向前移动 "步长"。
            emg_data.reset() ;
        }
    }
}

int times = 0 ;
MatrixXi  RRm, RRf;
/**
 * 处理缓存中的数据，
 * @param emg_data 存放的是m*n的数据，其中m为通道数，n是窗口的大小
 */
void process_window(EmgData &emg_data
                    , MatrixXf &Qm, MatrixXf &wm,MatrixXf &Qf,MatrixXf &wf
                    ,MatrixXf  &Semf, MatrixXf &Sem, MatrixXf &Sef
                    ,MatrixXi &qrsM,MatrixXi  &qrsf
                    ){
//    // 按照通道数来遍历得到缓存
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
    int fs = FS ;
    online(fs, R_DELAY, ECG, Qm, wm, Qf, wf, Semf, Sem, Sef, qrsM, qrsf);
    int mhr, fhr;
    MatrixXf  Sem_step, Sef_step, Semf_step;
    if (0 == times){
        RRm=diff(qrsM.cast<float>()).cast<int>();
        RRf=diff(qrsf.cast<float>()).cast<int>();

        //心率计算，单位 次/分
        mhr=int(floor(60.0*fs/RRm.mean()));
        fhr=int(floor(60.0*fs/RRf.mean()));
        cout<<"母亲心率：："<<mhr<<endl;
        cout<<"胎儿心率：："<<fhr<<endl;
        //取整体心电数据
        Sef_step = Sef;
        Sem_step = Sem;
        Semf_step = Semf;
        qrsM.resize(0,0);
        qrsf.resize(0,0);
        goto end ;
    }
    if(qrsM.size()<MOTHER_THRE){
        cout<<"mother heart rate <"<<float(WINDOW_SIZE*INTER/FS)*MOTHER_THRE<<"times/min";
    }
    else{
        RRm=diff(qrsM.bottomRows(MOTHER_THRE).cast<float>()).cast<int>();
    }

    if(qrsf.size()<FETAL_THRE){
        cout<<"fetal heart rate <"<<float(WINDOW_SIZE*INTER/FS)*FETAL_THRE<<"times/min";
    }
    else{
        RRf=diff(qrsf.bottomRows(FETAL_THRE).cast<float>()).cast<int>();
    }
//            RRm=diff(qrsM.bottomRows(3).cast<float>()).cast<int>();
//            RRf=diff(qrsf.bottomRows(4).cast<float>()).cast<int>();
//            cout<<RRf<<endl;

    //心率计算 单位 次/分
    mhr=int(floor(60.0*fs/RRm.mean()));
    fhr=int(floor(60.0*fs/RRf.mean()));
//                    parm_out(qrsM.cast<float>(), qrsf, RRm, RRf, mhr, fhr);
    //对心电波形，取步长内的数据
    //注意此处，如果online里用了插值函数，即对数据进行扩展，则频率为采样频率的两倍，时间轴需注意
    Sef_step = Sef.bottomRows(WINDOW_STEP * INTER);
    Sem_step = Sem.bottomRows(WINDOW_STEP * INTER);
    Semf_step = Semf.bottomRows(WINDOW_STEP * INTER);
    cout<<endl;
    cout<<"母亲心率：："<<mhr<<endl;
    cout<<"胎儿心率：："<<fhr<<endl;
    qrsM.resize(0,0);
    qrsf.resize(0,0);
end:
    times++ ;
}
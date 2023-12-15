//
// Created by JasonChen on 2023/11/1.
//

#include <cstdlib>
#include "online.h"
#include "offline.h"
#include <file_utils.h>
#include "constant.h"
#include "emg_data.h"
#include "devicerawdata.h"

/**
 * 处理缓存中的数据，
 * @param emg_data 存放的是m*n的数据，其中m为通道数，n是窗口的大小
 */
void process_window(EmgData &emg_data){
    int single_channel_size = emg_data.getSingleChannelSize() ;
    // 得到当前缓存中的通道数，eg：16
    int channel_size = emg_data.getChannels() ;
    // 按照通道数来遍历得到缓存
    for (int i = 0; i < channel_size; ++i) {
        std::string  content ;
        content.append("\r\n") ;
        for (int j = 0; j < single_channel_size; ++j) {
            float f = emg_data.get(i,j) ;
            content.append(std::to_string(f)).append(",") ;
        }
//        if (0 == i) {
//            std::cout << content << std::endl;
//        }
    }

}

/**
 * 主要参数
 * @param reset 是否进行离线处理
 * @param Semf_step 步长内的滤波后的原始通道信号，含母心和胎心
 * @param Sef_step 步长内的胎儿心电
 * @param Sem_step 步长内的母亲心电
 * @param RRm 母亲心率变化（RR间隔）
 * @param RRf 胎儿心率变化（RR间隔）
 * @param mhr 母亲心率
 * @param fhr 胎儿心率
 * @param Qm,wm,Qf,wf 离线参数，离线时保存下来，在线第一次滑窗时，读取出来
 * @update 2023/11/22
*/

int main() {
    system("chcp 65001");
    //初始化
    bool reset= true;
    int fs = FS;
    MatrixXf  Sem_step, Sef_step, Semf_step;
    MatrixXi  RRm, RRf;
    int mhr, fhr;
    MatrixXf Qm(CHANNELS,CHANNELS),wm(CHANNELS,CHANNELS),Qf(CHANNELS*(2*R_delay+1),CHANNELS*(2*R_delay+1)),wf(CHANNELS*(2*R_delay+1),CHANNELS*(2*R_delay+1));
#ifdef ENABLE_READING_DATA_FROM_FOLDER
    //将文件中的数据解析后放到内存依便后续使用
    vector<vector<float>> emg_values ;

    for (int i = 0; i < CHANNELS; ++i) {
        vector<float> c  ;
        emg_values.push_back(c) ;
    }
//    test(v) ;
    // 获得当前程序执行的路径
    string current_process_path = get_current_process_path() ;
    // 拼接当前数据文件夹所在的目录
#ifdef ENABLE_PARSE_FILTER
    string dataset_path = concat_path(current_process_path, 3, "data","filter","default") ;
    // 解析数据文件夹中的内容，并放到缓存emg_values中
    parse_dataset(dataset_path,true,emg_values ,CHANNELS, START_CHANNEL, IMU_CHANNEL_ID) ;

    int point_size = emg_values[0].size() ;
    // 分离数据，模拟实际使用情况。存储CHANNELS的数据
    EmgData emg_data(CHANNELS, WINDOW_SIZE, WINDOW_STEP) ;
    // 遍历当前的的点数量
    for (int i = 0; i < point_size; ++i) {
        // 模拟实际情况，按照一个通道一次写入一个点模拟。
        for (int j = 0; j < CHANNELS; ++j) {
            float point = emg_values[j].at(i);
            emg_data.write(j,point) ;
        }
        // 判断窗口是否已满
        if (emg_data.is_full()){
            // 处理窗口中的数据，窗口的数据是根据步长和窗长来的，
            // 比如emg_values中单个通道的数据为1000点，窗长为100，步长为10，那么窗口的数据依次为
            // 1. 1～100范围的点
            // 2. 10～110范围的点
            // 3. 20~120范围的点
            process_window(emg_data);
            // 数据向前移动 "步长"。
            emg_data.reset() ;
        }
    }
#else

    //////test
    ////5000点数据，顺序执行离线和在线操作
    /// 取前1000点求离线参数，1000点之后的数据使用得到的离线参数进行滑窗处理

    FILE *ehg;
    MatrixXf ECG(5000,4);



    if((ehg=fopen("G:\\algo_12_15\\algo(1)\\algo\\algo_test_200hz_5000.txt","r"))==NULL){
        printf("can not open data file\n");
        exit(0);
    }
    float x,y,z,q,u,v,o;


    for (int i=0;i<5000;i++){
        fscanf(ehg,"%f  %f  %f  %f",&x,&y,&z,&q);
        ECG(i,0)=x;
        ECG(i,1)=y;
        ECG(i,2)=z;
        ECG(i,3)=q;
//        ECG(i,4)=u;
//        ECG(i,5)=v;
//        ECG(i,6)=o;

    }

    fclose(ehg);
//  离线操作部分，取前1000点
    offline(fs, R_delay, ECG.topRows(1000), Qm, wm, Qf, wf);
    //判断离线参数是否含有nan或是否全0
    if((Qm.array().isNaN().any())||(wm.array().isNaN().any())||(Qf.array().isNaN().any())||(wf.array().isNaN().any())||(!Qm.any())||(!Qf.any())||(!wm.any())||(!wf.any())){
        cout<<"offline Qm, wm, Qf, wf error"<<endl;
        exit('0');
    }
#ifdef main_LOG_ON
    cout<<"Qm::"<<endl;
    cout<<Qm<<endl;
    cout<<"wm::"<<endl;
    cout<<wm<<endl;
    cout<<"Qf::"<<endl;
    cout<<Qf<<endl;
    cout<<"wf::"<<endl;
    cout<<wf<<endl;
#endif



#ifdef online_test
////在线测试
    MatrixXf ECG0=ECG.bottomRows(4000);
    int len=WINDOW_SIZE;
    int k=0,flag=0;
    MatrixXf Semf(WINDOW_SIZE,1),Sem(WINDOW_SIZE*inter,1), Sef(WINDOW_SIZE*inter,1);
    Semf=MatrixXf::Zero(WINDOW_SIZE,1);
    Sem=MatrixXf::Zero(WINDOW_SIZE*inter,1);
    Sef=MatrixXf::Zero(WINDOW_SIZE*inter,1);
    MatrixXi qrsM, qrsf;
    //初始化
    qrsM=MatrixXi::Zero(1,1);
    qrsf=qrsM;




//    k = 6;
//    len = 3000;

//设置滑窗次数，窗长为1000，步长为20
    while(len<=4000){
        MatrixXf ECG1=ECG0.middleRows(WINDOW_STEP*k,WINDOW_SIZE);
        if (flag == 0) {
            fs=200;
            flag = 1;
            //第一次滑窗,输出整个窗口的数据？
            //第一次需从文件读取离线参数，
            ////从文件读取数据并保存到矩阵中

            online(fs, R_delay, ECG1, Qm, wm, Qf, wf, Semf, Sem, Sef, qrsM, qrsf);
            //心率变化RR间隔,第一次直接取全部计算？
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
        } else {
            //不是第一次滑窗，参数已经存在
            fs=200;
            online(fs, R_delay, ECG1, Qm, wm, Qf, wf, Semf, Sem, Sef, qrsM, qrsf);
            //由于步长限制，若为1s，则可能母亲心跳只有1次，则不能计算RR值，因此暂且对母亲取窗口得到的数据的最后3个，约2秒，对胎儿取4个，约2秒
//            cout<<qrsf<<endl;
            if(qrsM.size()<mother_thre){
                cout<<"mother heart rate <"<<float(WINDOW_SIZE*inter/FS)*mother_thre<<"times/min";
            }
            else{
                RRm=diff(qrsM.bottomRows(mother_thre).cast<float>()).cast<int>();
            }

            if(qrsf.size()<fetal_thre){
                cout<<"fetal heart rate <"<<float(WINDOW_SIZE*inter/FS)*fetal_thre<<"times/min";
            }
            else{
                RRf=diff(qrsf.bottomRows(fetal_thre).cast<float>()).cast<int>();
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
            Sef_step = Sef.bottomRows(WINDOW_STEP * inter);
            Sem_step = Sem.bottomRows(WINDOW_STEP * inter);
            Semf_step = Semf.bottomRows(WINDOW_STEP * inter);
            cout<<endl;
            cout<<"第"<<k<<"次::"<<endl;
            cout<<len<<endl;
            cout<<"母亲心率：："<<mhr<<endl;
            cout<<"胎儿心率：："<<fhr<<endl;
            qrsM.resize(0,0);
            qrsf.resize(0,0);
        }
        k+=1;
        len+=WINDOW_STEP;
    }
#endif






////    reset=true 离线处理
//    if(reset) {
//        string dataset_path = concat_path(current_process_path, 3, "data", "raw", "default");
//        // 解析数据文件夹中的内容，并放到缓存emg_values中
//
//        ////
//        parse_dataset(dataset_path, false, emg_values, CHANNELS, START_CHANNEL, IMU_CHANNEL_ID);
//        // 模拟缓冲区，用来缓冲设备传过来的原始数据，并进行滤波。
//        // 内部每个通道使用 FILTER_DATA_CACHE_SIZE*1.5循环数组来存储原始数据。
//        // 其中FILTER_DATA_CACHE_SIZE为用于参与滤波最小的点数，
//        // point_size_in_single_package为滤波的数据大小，放在循环数组中最后的位置。循环数组中其余数据皆为历史数据
//        DeviceRawData deviceRawData(CHANNELS);
//
//        //设置离线数据大小
//        EmgData emg_data(CHANNELS, OFFLINE_SIZE, WINDOW_STEP);
//        int point_size = emg_values[0].size();
//        // 模拟每包中每个通道含的点数量
//        const int point_size_in_single_package = 3;
//        for (int i = 0, k = 0; i < point_size; ++i) {
//            // 模拟实时填充设备缓冲池
//            for (int j = 0; j < CHANNELS; ++j) {
//                float point = emg_values[j].at(i);
//                deviceRawData.write(j, point);
//            }
//            // 模拟实时情况，即当解析完一个包的情况
//            if (0 != i % point_size_in_single_package) continue;
//            // 开始滤波
//            for (int j = 0; j < CHANNELS; ++j) {
//                auto *dest = new double[point_size_in_single_package]();
//                // 调用每个通道的滤波函数
//                deviceRawData.filter(j, point_size_in_single_package, dest);
//                // 将滤波后的数据填充到，CHANNELs中的缓存中
//                for (int k1 = 0; k1 < point_size_in_single_package; ++k1) {
//                    emg_data.write(j, dest[k1]);
//                }
//
//                delete[] dest;
//            }
//            // 判断窗口是否已满
//            if (emg_data.is_full()) {
//                //离线窗口已满
//                //将emg_data中的数据转成ECG矩阵
//
//                int size = emg_data.getSingleChannelSize() ;
//                MatrixXf ECG( size, CHANNELS);
//                for (int m = 0; m < size; ++m) {
//                    for (int n = 0; n < emg_data.getChannels(); ++n) {
//                        float f = emg_data.get(n,m) ;
//                        ECG(m,n) = f ;
//                    }
//                }
//
////                FILE *ehg;
////
////                if((ehg=fopen("G:/algo_out1.txt","w"))==NULL){
////                    printf("can not open data file\n");
////                    exit(0);
////                }
////                for (int i1=0;i<ECG.rows();i1++){
////                    fprintf(ehg,"%f  %f  %f  %f",&ECG(i1,0),&ECG(i1,1),&ECG(i1,2),&ECG(i1,3));
////                }
//
//
//                cout<<ECG.topRows(10)<<endl;
//                cout<<ECG.bottomRows(10)<<endl;
//                offline(fs, R_delay, ECG, Qm, wm, Qf, wf);
//                ////将Qm,wm,Qf,wf保存到data/param目录下
//                emg_data.reset();
//            }
//        }
//    }else {
//        //数据位置
//        string dataset_path = concat_path(current_process_path, 3, "data", "raw", "default");
//        //离线参数位置
//        string paraset_path = concat_path(current_process_path, 2, "data", "param");
//
//        // 解析数据文件夹中的内容，并放到缓存emg_values中
//        parse_dataset(dataset_path, false, emg_values, CHANNELS, START_CHANNEL, IMU_CHANNEL_ID);
//        // 模拟缓冲区，用来缓冲设备传过来的原始数据，并进行滤波。
//        // 内部每个通道使用 FILTER_DATA_CACHE_SIZE*1.5循环数组来存储原始数据。
//        // 其中FILTER_DATA_CACHE_SIZE为用于参与滤波最小的点数，
//        // point_size_in_single_package为滤波的数据大小，放在循环数组中最后的位置。循环数组中其余数据皆为历史数据
//        DeviceRawData deviceRawData(CHANNELS);
//        EmgData emg_data(CHANNELS, WINDOW_SIZE, WINDOW_STEP);
//        int point_size = emg_values[0].size();
//        // 模拟每包中每个通道含的点数量
//        const int point_size_in_single_package = 3;
//        for (int i = 0, first = 0; i < point_size; ++i) {
//            // 模拟实时填充设备缓冲池
//            for (int j = 0; j < CHANNELS; ++j) {
//                float point = emg_values[j].at(i);
//                deviceRawData.write(j, point);
//            }
//            // 模拟实时情况，即当解析完一个包的情况
//            if (0 != i % point_size_in_single_package) continue;
//            // 开始滤波
//            for (int j = 0; j < CHANNELS; ++j) {
//                auto *dest = new double[point_size_in_single_package]();
//                // 调用每个通道的滤波函数
//                deviceRawData.filter(j, point_size_in_single_package, dest);
//                // 将滤波后的数据填充到，CHANNELs中的缓存中
//                for (int k = 0; k < point_size_in_single_package; ++k) {
//                    emg_data.write(j, dest[k]);
//                }
//
//                delete[] dest;
//            }
//            // 判断窗口是否已满
//            if (emg_data.is_full()) {
//
//                // 处理窗口中的数据，窗口的数据是根据步长和窗长来的，
//                // 比如emg_values中单个通道的数据为1000点，窗长为100，步长为10，那么窗口的数据依次为
//                // 1. 1～100范围的点
//                // 2. 10～110范围的点
//                // 3. 20~120范围的点
//                int size = emg_data.getSingleChannelSize() ;
//                MatrixXf ECG( size, CHANNELS),Semf, Sem, Sef, qrsf;
//                MatrixXi qrsM;
//
//                for (int m = 0; m < size; ++m) {
//                    for (int n = 0; n < emg_data.getChannels(); ++n) {
//                        float f = emg_data.get(n,m) ;
//                        ECG(m,n) = f ;
//                    }
//                }
//
//                ////此处将缓存的信号转为 矩阵ECG
//                //处理窗口中的数据，并输出整个窗口的结果
//                if (first == 0) {
//                    first = 1;
//                    //第一次滑窗,输出整个窗口的数据？
//                    //第一次需从文件读取离线参数，
//                    ////从文件读取数据并保存到矩阵中
//
//                    online(fs, R_delay, ECG, Qm, wm, Qf, wf, Semf, Sem, Sef, qrsM, qrsf);
//                    //心率变化RR间隔,第一次直接取全部计算？
//                    RRm=diff(qrsM.cast<float>()).cast<int>();
//                    RRf=diff(qrsf.cast<float>()).cast<int>();
//
//                    //心率计算，单位 次/分
//                    mhr=int(floor(60.0/RRm.mean()));
//                    fhr=int(floor(60.0/RRf.mean()));
//                    //取整体心电数据
//                    Sef_step = Sef;
//                    Sem_step = Sem;
//                    Semf_step = Semf;
//                } else {
//                    //不是第一次滑窗，参数已经存在
//                    online(fs, R_delay, ECG, Qm, wm, Qf, wf, Semf, Sem, Sef, qrsM, qrsf);
//                    //由于步长限制，若为1s，则可能母亲心跳只有1次，则不能计算RR值，因此暂且对母亲取窗口得到的数据的最后3个，约2秒，对胎儿取4个，约2秒
//                    RRm=diff(qrsM.bottomRows(3).cast<float>()).cast<int>();
//                    RRf=diff(qrsf.bottomRows(4).cast<float>()).cast<int>();
//
//                    //心率计算 单位 次/分
//                    mhr=int(floor(60.0/RRm.mean()));
//                    fhr=int(floor(60.0/RRf.mean()));
////                    parm_out(qrsM.cast<float>(), qrsf, RRm, RRf, mhr, fhr);
//                    //对心电波形，取步长内的数据
//                    //注意此处，如果online里用了插值函数，即对数据进行扩展，则频率为采样频率的两倍，时间轴需注意
//                    Sef_step = Sef.bottomRows(WINDOW_STEP * inter);
//                    Sem_step = Sem.bottomRows(WINDOW_STEP * inter);
//                    Semf_step = Semf.bottomRows(WINDOW_STEP * inter);
//                }
//                process_window(emg_data);
//                // 数据向前移动 "步长"。
//                emg_data.reset();
//            }
//        }
//    }
#endif

#endif
#ifdef ENABLE_TEST_CACHE
#ifndef ENABLE_READING_DATA_FROM_FOLDER
    EmgData emg_data(CHANNELS, WINDOW_SIZE, WINDOW_STEP) ;
#endif
    for (int i = 0; i < 200; ++i) {
        for (int j = 0; j < CHANNELS; ++j) {
            float f = (j * 100) + i ;
            emg_data.write(j,f) ;
        }
        // 判断窗口是否塞满
        if (emg_data.is_full()){
        // 取出窗口中的数据
            process_window(emg_data);
            emg_data.reset() ;
        }
    }
#endif

}
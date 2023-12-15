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
#include <simulation.h>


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
#define SIMULATION
#ifdef SIMULATION
    simulation() ;
#else
    system("chcp 65001");
    //初始化
    bool reset= true;
    int fs = 200;
    MatrixXf  Sem_step, Sef_step, Semf_step;
    MatrixXi  RRm, RRf;
    int mhr, fhr;
    MatrixXf Qm(CHANNELS,CHANNELS),wm(CHANNELS,CHANNELS),Qf(CHANNELS*(2*R_delay+1),CHANNELS*(2*R_delay+1)),wf(CHANNELS*(2*R_delay+1),CHANNELS*(2*R_delay+1));
#ifdef ENABLE_READING_DATA_FROM_FOLDER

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


    string current_process_path = get_current_process_path() ;
    string dataset_path = concat_path(current_process_path, 3,"..", "data","algo_test_200hz_5000.txt") ;
    if((ehg=fopen(dataset_path.c_str(),"r"))==NULL){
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
        cout<<"offline parameter error"<<endl;
        exit('0');
    }
    cout<<"Qm::"<<endl;
    cout<<Qm<<endl;
    cout<<"wm::"<<endl;
    cout<<wm<<endl;
    cout<<"Qf::"<<endl;
    cout<<Qf<<endl;
    cout<<"wf::"<<endl;
    cout<<wf<<endl;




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

//设置滑窗次数，窗长为1000，步长为20
    while(len<=1500){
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
            cout<<qrsf<<endl;
            RRm=diff(qrsM.bottomRows(3).cast<float>()).cast<int>();
            RRf=diff(qrsf.bottomRows(4).cast<float>()).cast<int>();
            cout<<RRf<<endl;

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
#endif
}
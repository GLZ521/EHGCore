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
//    system("chcp 65001");
//#define SIMULATION

#ifdef SIMULATION
    simulation() ;
#else
    system("chcp 65001");
    //初始化
    bool reset= true;
    int fs = FS;
    MatrixXf  Sem_step, Sef_step, Semf_step;
    MatrixXi  RRm, RRf;
    int mhr, fhr;
    MatrixXf Qm(CHANNELS,CHANNELS),wm(CHANNELS,CHANNELS),Qf(CHANNELS*(2*R_DELAY+1),CHANNELS*(2*R_DELAY+1)),wf(CHANNELS*(2*R_DELAY+1),CHANNELS*(2*R_DELAY+1));

    //////test
    ////5000点数据，顺序执行离线和在线操作
    /// 取前1000点求离线参数，1000点之后的数据使用得到的离线参数进行滑窗处理

    /// 初始化离线操作开始
    int offline_on = 1;
    /// 初始化在线操作开始
    int online_on = 1;
    /// 总数据长度
    int data_length = 12000;
    /// 总数据
    MatrixXf ECG(data_length,CHANNELS);
    /// 当前数据所在位置
    int len=WINDOW_SIZE;
    /// 上次输出数据所在位置
    int last_len=0;
    /// offline中报错
    int offline_err = 0;
    char * loadpath = "E:\\project1\\ECG_mat2c-dev-integration_android\\data\\filter_200Hz_35000.txt";
    file_input(loadpath,ECG,data_length);

//    int res_length = data_length - WINDOW_SIZE;
//    MatrixXf ECG0=ECG.bottomRows(res_length);
    int k=0;
    MatrixXf Semf(WINDOW_SIZE,1),Sem(WINDOW_SIZE*INTER,1), Sef(WINDOW_SIZE*INTER,1);
    Semf=MatrixXf::Zero(WINDOW_SIZE,1);
    Sem=MatrixXf::Zero(WINDOW_SIZE*INTER,1);
    Sef=MatrixXf::Zero(WINDOW_SIZE*INTER,1);
    MatrixXi qrsM, qrsf;
    //初始化
    qrsM=MatrixXi::Zero(1,1);
    qrsf=qrsM;

//    k = 8;
//    len = res_length;
///设置滑窗次数，窗长为1000，步长为200
    while(len<=data_length){
        MatrixXf ECG1=ECG.middleRows(WINDOW_STEP*k,WINDOW_SIZE);
        ///  离线操作部分，取前1000点
        if(offline_on){
            fs = FS;
            offline(fs, R_DELAY, ECG1, Qm, wm, Qf, wf,offline_err);
            //判断离线参数是否含有nan或是否全0
            if(offline_err||(Qm.array().isNaN().any())||(wm.array().isNaN().any())||(Qf.array().isNaN().any())||(wf.array().isNaN().any())||(!Qm.any())||(!Qf.any())||(!wm.any())||(!wf.any())){
                cout<<"offline Qm, wm, Qf, wf error!"<<endl;
                cout<<"use next-step data to try again!"<<endl;
                len+=WINDOW_STEP*off_wrong_step;
                if(k==0){
                    last_len+=WINDOW_STEP*off_wrong_step;
                }
                k+=off_wrong_step;
                offline_err = 0;
                continue;
            }
#ifdef MAIN_LOG_ON
            cout<<"Qm::"<<endl;
            cout<<Qm<<endl;
            cout<<"wm::"<<endl;
            cout<<wm<<endl;
            cout<<"Qf::"<<endl;
            cout<<Qf<<endl;
            cout<<"wf::"<<endl;
            cout<<wf<<endl;
#endif
            offline_on = 0;
        }
        else{
            online_on=1;
            while(offline_on==0 && online_on==1){
                ////从文件读取数据并保存到矩阵中
                fs = FS;
                online(fs, R_DELAY, ECG1, Qm, wm, Qf, wf, Semf, Sem, Sef, qrsM, qrsf,offline_on);
                //由于步长限制，若为1s，则可能母亲心跳只有1次，则不能计算RR值，因此暂且对母亲取窗口得到的数据的最后3个，约2秒，对胎儿取4个，约2秒
                if(qrsM.size()<MOTHER_THRE){
                    cout<<"mother heart rate <"<<float(WINDOW_SIZE*INTER/FS)*MOTHER_THRE<<"times/min";
                    cout<<"use next-step data to try offline!"<<endl;
                    offline_on = 1;
                }
                else{
                    RRm=diff(qrsM.bottomRows(MOTHER_THRE).cast<float>()).cast<int>();
                }

                if(qrsf.size()<FETAL_THRE){
                    cout<<"fetal heart rate <"<<float(WINDOW_SIZE*INTER/FS)*FETAL_THRE<<"times/min";
                    cout<<"use next-step data to try offline!"<<endl;
                    offline_on = 1;
                }
                else{
                    RRf=diff(qrsf.bottomRows(FETAL_THRE).cast<float>()).cast<int>();
                }
//            cout<<RRf<<endl;
                //心率计算 单位 次/分
                mhr=int(floor(60.0*fs/RRm.mean()));
                fhr=int(floor(60.0*fs/RRf.mean()));
//                    parm_out(qrsM.cast<float>(), qrsf, RRm, RRf, mhr, fhr);
#ifdef MAIN_LOG_ON
                cout<<"before Sef_step is right!"<<endl;
#endif
                //对心电波形，取步长内的数据
                //注意此处，如果online里用了插值函数，即对数据进行扩展，则频率为采样频率的两倍，时间轴需注意
                ////这里如果offline一直报错，将导致max(len-last_len,WINDOW_SIZE)中可能只能取到WINDOW_SIZE长度
                ////例如中间连续offline报错
                Sef_step = Sef.bottomRows(min(len-last_len,WINDOW_SIZE) * INTER);
                Sem_step = Sem.bottomRows(min(len-last_len,WINDOW_SIZE) * INTER);
                Semf_step = Semf.bottomRows(min(len-last_len,WINDOW_SIZE));
#ifdef MAIN_LOG_ON
                cout<<"after Sef_step is right!"<<endl;
#endif
                cout<<"第 "<<last_len<<" 到 "<<len<<"长度中：："<<endl;
                cout<<"母亲心率：："<<mhr<<endl;
                cout<<"胎儿心率：："<<fhr<<endl;
                qrsM.resize(0,0);
                qrsf.resize(0,0);
                last_len = len;
                online_on=0;
            }
        }
        ///若online中出现错误，此时需重跑offline_on，令步长多增长，即数据多往后移动部分长度，避免后续出现错误
        if(offline_on){
            k+=off_wrong_step;
            len+=WINDOW_STEP*off_wrong_step;
        }
        ///若online中未出现错误，即按照步长移动
        else{
            k+=1;
            len+=WINDOW_STEP;
        }
    }
#endif
}
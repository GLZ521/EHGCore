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
    int fs = FS;
    MatrixXf  Sem_step, Sef_step, Semf_step;
    MatrixXi  RRm, RRf;
    int mhr, fhr;
    MatrixXf Qm(CHANNELS,CHANNELS),wm(CHANNELS,CHANNELS),Qf(CHANNELS*(2*R_DELAY+1),CHANNELS*(2*R_DELAY+1)),wf(CHANNELS*(2*R_DELAY+1),CHANNELS*(2*R_DELAY+1));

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
    offline(fs, R_DELAY, ECG.topRows(1000), Qm, wm, Qf, wf);
    //判断离线参数是否含有nan或是否全0
    if((Qm.array().isNaN().any())||(wm.array().isNaN().any())||(Qf.array().isNaN().any())||(wf.array().isNaN().any())||(!Qm.any())||(!Qf.any())||(!wm.any())||(!wf.any())){
        cout<<"offline Qm, wm, Qf, wf error"<<endl;
        exit('0');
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



#ifdef ONLINE_TEST
////在线测试
    MatrixXf ECG0=ECG.bottomRows(4000);
    int len=WINDOW_SIZE;
    int k=0,flag=0;
    MatrixXf Semf(WINDOW_SIZE,1),Sem(WINDOW_SIZE*INTER,1), Sef(WINDOW_SIZE*INTER,1);
    Semf=MatrixXf::Zero(WINDOW_SIZE,1);
    Sem=MatrixXf::Zero(WINDOW_SIZE*INTER,1);
    Sef=MatrixXf::Zero(WINDOW_SIZE*INTER,1);
    MatrixXi qrsM, qrsf;
    //初始化
    qrsM=MatrixXi::Zero(1,1);
    qrsf=qrsM;


//设置滑窗次数，窗长为1000，步长为20
    while(len<=4000){
        MatrixXf ECG1=ECG0.middleRows(WINDOW_STEP*k,WINDOW_SIZE);
        if (flag == 0) {
            fs=200;
            flag = 1;
            //第一次滑窗,输出整个窗口的数据？
            //第一次需从文件读取离线参数，
            ////从文件读取数据并保存到矩阵中

            online(fs, R_DELAY, ECG1, Qm, wm, Qf, wf, Semf, Sem, Sef, qrsM, qrsf);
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
            online(fs, R_DELAY, ECG1, Qm, wm, Qf, wf, Semf, Sem, Sef, qrsM, qrsf);
            //由于步长限制，若为1s，则可能母亲心跳只有1次，则不能计算RR值，因此暂且对母亲取窗口得到的数据的最后3个，约2秒，对胎儿取4个，约2秒
//            cout<<qrsf<<endl;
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


}
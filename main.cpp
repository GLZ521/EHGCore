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
    /**
     * 1. 共享内存：加锁，性能降低
     * 2. 队列通信：生产者，消费者模型
     *          实时计算参数线程（生产者）（跑耗时操作无所谓） -> 参数队列 -> 在线计算胎心（消费者）线程
     *          在线计算胎心（消费者）线程：
     *              a: 如果队列为空，没有新的参数，不更新参数，如果队列不为空，取到为空再更新参数（这个操作需要加锁...）。0.00001可能无所谓，
     *              b: 异步通知：
     *                      队列为空，在线计算胎心（消费者）线程不用管的
     *                      队列不为空，在线计算胎心（消费者）线程会收到信号，再去队列里去取数据。
     *                          1） 第三个线程来判断队列，再给在线计算胎心（消费者）线程发信号。
     *                          2） 在线计算胎心（消费者）线程 会向实时计算参数线程（生产者） 注册一个函数。生产者有数据时，调用这个函数。这个函数主要功能是更新参数
     */
//    static int median_sorted_size = 10 ;
//    int positions_of_data_in_sorted_array[median_sorted_size] ;
//    memset(positions_of_data_in_sorted_array, 0, sizeof(int) * median_sorted_size) ;
//    string str ;
//    for (int j = 0; j < median_sorted_size; ++j) {
//        int index = j  ;
//        int t = positions_of_data_in_sorted_array[index % median_sorted_size] ;
//        str += to_string(t) ;
//        str += "," ;
//    }
//    cout << str << endl ;
//    int last_remove_index_in_position_of_data_in_sorted_array = 0 ;
//    for (int i = 0; i < 20; ++i) {
//        // 模拟移除
//       int v = positions_of_data_in_sorted_array[last_remove_index_in_position_of_data_in_sorted_array] ;
//        int last_value_index = i ;
//        // 移动当前数据，即更新last_value_index
//        positions_of_data_in_sorted_array[last_remove_index_in_position_of_data_in_sorted_array] = last_value_index ;
//
//        last_remove_index_in_position_of_data_in_sorted_array++ ;
//        if (last_remove_index_in_position_of_data_in_sorted_array >= median_sorted_size){
//            last_remove_index_in_position_of_data_in_sorted_array = 0 ;
//        }
//
//        string s(" current cache:") ;
//        for (int j = 0; j < median_sorted_size; ++j) {
//            int index = j + last_remove_index_in_position_of_data_in_sorted_array ;
//            int t = positions_of_data_in_sorted_array[index % median_sorted_size] ;
//            s += to_string(t) ;
//            s += "," ;
//        }
//        cout << "move value:" << v << " last value:" << i <<  s<< endl ;
//    }
//#define SIMULATION
#ifdef SIMULATION
    simulation() ;
#else
    double start   = clock();
    system("chcp 65001");

    ///采样频率
    int fs = FS;
    ///母亲和胎儿心率
    int mhr, fhr;
    ///解混矩阵
    MatrixXf wm,wf,Qm(CHANNELS*(2*R_DELAY+1),CHANNELS*(2*R_DELAY+1)),Qf(CHANNELS*(2*R_DELAY+1),CHANNELS*(2*R_DELAY+1));

    //////test
    ////5000点数据，顺序执行离线和在线操作
    /// 取前1000点求离线参数，1000点之后的数据使用得到的离线参数进行滑窗处理

    /// 初始化离线操作开始
    int offline_on = 101;
    /// 初始化在线操作开始
    int online_on = 0;
    /// 总数据长度
    int data_length = 10000;
    /// 总数据
    MatrixXf ECG(data_length,CHANNELS);
    /// 当前数据所在位置
    int len=WINDOW_SIZE;
    /// 上次输出数据所在位置
    int last_len=0;
    /// offline中报错
    int offline_err = 0;
    ///从整个数据中剥离出的母亲心电
    MatrixXf Ecg_m = MatrixXf::Zero(data_length,1);
    ///从整个数据中剥离出的胎儿心电
    MatrixXf Ecg_f = MatrixXf::Zero(data_length,1);
    ///从整个数据中剥离出的混合心电
    MatrixXf Ecg_mf = MatrixXf::Zero(data_length,1);
    ///母亲、胎儿和混合心电信号的步长输出
    MatrixXf Sem_step, Sef_step, Semf_step;
    ///数据读取路径
    char * loadpath = "E:\\project1\\next term\\ECG_mat2c-main\\data\\filter_200Hz_35000.txt";
//    loadpath = "E:/project1/ECG_mat2c-dev-integration_android/data/algo_test_200hz_5000.txt";
    ///读取数据
    file_input(loadpath,ECG,data_length);
    ///k为当前窗长索引，初始化为0
    int k=0;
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
    ///每次输出数据长度
    int data_step;
    ///是否显示每次的QRS具体数值
    int show_QRS = 0;
    ///是否显示每次的解混矩阵具体数值
    int show_QW_mf = 0;
    ///
    float larger = 0;
//    ///纠错用
//    k = 19;
//    len = 1380;
//    last_len = 1360;

///设置滑窗次数，窗长为1000，步长为200
    while(len<=data_length){

        cout<<"k::"<<k<<endl;
        cout<<"!((k*WINDOW_STEP)%50)::"<<!((k*WINDOW_STEP)%OFF_WINDOW_STEP_K)<<endl;
        cout<<"offline_on::"<<offline_on<<endl;
        ///  离线操作部分，取前1000点
        if(offline_on>100 || !((k*WINDOW_STEP)%OFF_WINDOW_STEP_K)){
            MatrixXf ECG1=ECG.middleRows(WINDOW_STEP*k,OFF_WINDOW_SIZE_K);
            ///离线
            ///NOTE ECG数量更多，解混矩阵泛化性更好
            offline(fs, R_DELAY, ECG1, Qm, wm, Qf, wf,offline_err,larger);
            ///判断离线参数是否含有nan或是否全0
            if(offline_err||(Qm.array().isNaN().any())||(wm.array().isNaN().any())||(Qf.array().isNaN().any())||(wf.array().isNaN().any())||(!Qm.any())||(!Qf.any())||(!wm.any())||(!wf.any())){
                //TODO offline_err提示使用者，增加offline跑的次数
                //FIXME 有bug
                cout<<"offline Qm, wm, Qf, wf error!"<<endl;
                cout<<"use next-step data to try again!"<<endl;
                len  +=  WINDOW_STEP*off_wrong_step;
                if(k==0){
                    last_len  +=  WINDOW_STEP*off_wrong_step;
                }
                k+=off_wrong_step;
                offline_err = 0;
                offline_on  = 101;
                continue;
            }
            if(show_QW_mf){
                cout<<"Qm::"<<endl;
                cout<<Qm<<endl;
                cout<<"wm::"<<endl;
                cout<<wm<<endl;
                cout<<"Qf::"<<endl;
                cout<<Qf<<endl;
                cout<<"wf::"<<endl;
                cout<<wf<<endl;
            }
            offline_on = 0;
        }
        else{
            online_on=1;
            MatrixXf ECG1=ECG.middleRows(WINDOW_STEP*k,WINDOW_SIZE);
            while(online_on==1){
                ///在线
                online(fs, R_DELAY, ECG1, Qm, wm, Qf, wf, Semf, Sem, Sef, qrsM, qrsf,offline_on,mhr,fhr,larger);
                if (offline_on>100){
                    break;
                }
///未用上函数     parm_out(qrsM.cast<float>(), qrsf, RRm, RRf, mhr, fhr);
#ifdef MAIN_LOG_ON
                cout<<"before Sef_step is right!"<<endl;
#endif
                ///对心电波形，取步长内的数据
                ///注意此处，如果online里用了插值函数，即对数据进行扩展，则频率为采样频率的两倍，时间轴需注意
                ////这里如果offline一直报错，将导致max(len-last_len,WINDOW_SIZE)中可能只能取到WINDOW_SIZE长度
                ////例如中间连续offline报错，数据将一直后移
                ///此次数据段长度
                data_step = min(len-last_len,WINDOW_SIZE);
                Sem_step = Sem.bottomRows(data_step * INTER);
                Sef_step = Sef.bottomRows(data_step * INTER);
                Semf_step = Semf.bottomRows(data_step);
                Ecg_m.middleRows(last_len ,data_step) = Sem_step;
                Ecg_f.middleRows(last_len ,data_step) = Sef_step;
                Ecg_mf.middleRows(last_len,data_step) = Semf_step;
#ifdef MAIN_LOG_ON
//                cout<<"Sef_step.size():"<<Sef_step.rows()<<" * "<<Sef_step.cols()<<endl;
//                cout<<"Sem_step.size():"<<Sem_step.rows()<<" * "<<Sem_step.cols()<<endl;
//                cout<<"Semf_step.size():"<<Semf_step.rows()<<" * "<<Semf_step.cols()<<endl;
                cout<<"after Sef_step is right!"<<endl;
#endif
                cout<<"第 "<<last_len<<" 到 "<<len<<"长度中：："<<endl;
                cout<<"母亲心率：："<<mhr<<endl;
                cout<<"胎儿心率：："<<fhr<<endl;
                if(show_QRS){
                    cout<<"母亲QRS位置：："<<qrsM.array()+last_len<<endl;
                    cout<<"胎儿QRS位置：："<<qrsf.array()+last_len<<endl;
                }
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
//        ///纠错用
//        k = 49;
//        len = 1980;
//        last_len = 1960;
    }

    loadpath = "F:/m.txt";
    file_output(loadpath,Ecg_m);
    loadpath = "F:/f.txt";
    file_output(loadpath,Ecg_f);
    loadpath = "F:/mf.txt";
    file_output(loadpath,Ecg_mf);
    double finish   = clock();
    double duration = (double)(finish - start) / CLOCKS_PER_SEC;
    printf("all time is %f seconds\n", duration);
#endif
}
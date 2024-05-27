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


void get_need_file(string path, vector<string>& file, string ext)
{
    intptr_t file_handle = 0;
    struct _finddata_t file_info;
    string temp;
    if ((file_handle = _findfirst(temp.assign(path).append("/*" + ext).c_str(), &file_info)) != -1)
    {
        do
        {
            file.push_back(temp.assign(path).append("/").append(file_info.name));
        } while (_findnext(file_handle, &file_info) == 0);
        _findclose(file_handle);
    }
}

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
//    simulation() ;
    int fs = FS;
    ///母亲和胎儿心率
    int mhr, fhr;
    string file_path = R"(F:\dhg\data\device)";
    vector<string> my_file;
    string need_extension = "offline.txt";
    get_need_file(file_path, my_file, need_extension);
    for (int i = 0; i < my_file.size(); i++)
    {
        cout << "File " << i+1 << " is:" << my_file[i] << endl;
        MatrixXf ECG,Qm,Qf,wm,wf,Semf,Sem,Sef;
        MatrixXi qrsM,qrsf;
        int offline_on=0,offline_err=0;
        float larger=0;
        double ontime = 0,offtime=0;
//    double offtime = 0;
        int num_m=0,num_f=0;
       const char * loadpath =my_file[i].c_str();
        file_input1(loadpath,ECG,3000,16);
//    loadpath = "G:\\data\\Qm11.txt";
//    file_input(loadpath,Qm,48,48);
//    loadpath = "G:\\data\\Qf11.txt";
/**
 * ->                         32:4G 64+++               <-
 *
 */
//    file_input(loadpath,Qf,48,48);
//    loadpath = "G:\\data\\wm11.txt";
//    file_input(loadpath,wm,4,48);
//    loadpath = "G:\\data\\wf11.txt";
//    file_input(loadpath,wf,4,48);
        offline(fs, R_DELAY, ECG, Qm, wm, Qf, wf,offline_err,larger,offtime,num_m,num_f);
    }

//    MatrixXf ECG,Qm,Qf,wm,wf,Semf,Sem,Sef;
//    MatrixXi qrsM,qrsf;
//    int offline_on=0,offline_err=0;
//   float larger=0;
//    double ontime = 0,offtime=0;
////    double offtime = 0;
//    int num_m=0,num_f=0;
//    char * loadpath = "D:\\2024_04_02_18_49_25_offline.txt";
//    file_input1(loadpath,ECG,3003,16);
////    loadpath = "G:\\data\\Qm11.txt";
////    file_input(loadpath,Qm,48,48);
////    loadpath = "G:\\data\\Qf11.txt";
////    file_input(loadpath,Qf,48,48);
////    loadpath = "G:\\data\\wm11.txt";
////    file_input(loadpath,wm,4,48);
////    loadpath = "G:\\data\\wf11.txt";
////    file_input(loadpath,wf,4,48);
//    offline(fs, R_DELAY, ECG, Qm, wm, Qf, wf,offline_err,larger,offtime,num_m,num_f);
//    offline(fs, R_DELAY, ECG, Qm, wm, Qf, wf, Semf, Sem, Sef, qrsM, qrsf,offline_on,mhr,fhr,larger,ontime,num_m,num_f);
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
    int offline_on = 1001;
//    /// 初始化在线操作开始
//    int online_on = 0;
    /// 总数据长度
    int data_length = 13000;
    /// 总数据
    MatrixXf ECG(data_length,CHANNELS);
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
    char * loadpath = "E:\\gitproject\\ECG_mat2c\\data\\filter_200Hz_35000.txt";
    loadpath = "C:\\Users\\syf\\Desktop\\5-8-1631.txt";
    ///读取数据
    file_input(loadpath,ECG,data_length);
    /// 当前数据所在位置
    int len = OFF_WINDOW_SIZE_K;
    /// 起始输出数据所在位置
    int begin_len = OFF_WINDOW_SIZE_K;
    /// 上次输出数据所在位置
    int last_len = 0;
    ///k为当前窗长索引，初始化为一个离线窗长的最后索引所代表的off_k
    int off_k = OFF_WINDOW_SIZE_K/WINDOW_STEP;
    cout<<"off_k::"<<off_k<<endl;
    int k = off_k;
    ///k为当前窗长索引，初始化为一个离线窗长的最后索引所代表的off_k
    int on_k = WINDOW_SIZE/WINDOW_STEP;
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
    ///母亲和胎儿的RR曲线
    MatrixXi RRm,RRf;
    ///每次输出数据长度
    int data_step;
    ///是否显示每次的QRS具体数值
    int show_QRS = 0;
    ///是否显示每次的解混矩阵具体数值
    int show_QW_mf = 0;
    ///放大倍数
    float larger = 0;
    ///offline跑错的次数,抵消offline跑错后数据的步进
    ///因为online和offline应该是双线程的，offline不应该影响online的输出
    int offline_wrong_num = 0;
    ///记录在线错误个数，方便数据拼接
    int online_wrong_num = 0;
    int offline_on_before = offline_on;
    /// 统计一共跑的时间
    double ontime = 0;
    double offtime = 0;
    int num_m=0,num_f=0;
///设置滑窗次数，窗长为1000，步长为200
    while(len<=data_length){
        ///输出提示部分
        cout<<"k::"<<k<<endl;
        if(len == begin_len){
            cout<<"begin_len is: "<<begin_len<<endl;
        }
        ///  离线操作部分，取前3000点
        if(offline_on>1000 || !((k*WINDOW_STEP)%OFF_WINDOW_STEP_K)){
            ///输出提示部分
            cout<<"!((k*WINDOW_STEP)%OFF_WINDOW_STEP_K)::"<<!((k*WINDOW_STEP)%OFF_WINDOW_STEP_K)<<endl;
            cout<<"offline_on::"<<offline_on<<endl;
            cout<<"offline begin!"<<endl;
            MatrixXf ECG1=ECG.middleRows(WINDOW_STEP*(k-off_k),OFF_WINDOW_SIZE_K);
            ///离线
            ///NOTE ECG数量更多，解混矩阵泛化性更好
            offline(fs, R_DELAY, ECG1, Qm, wm, Qf, wf,offline_err,larger,offtime,num_m,num_f);
            ///判断离线参数是否含有nan或是否全0
            if(offline_err||(Qm.array().isNaN().any())||(wm.array().isNaN().any())||(Qf.array().isNaN().any())||(wf.array().isNaN().any())||(!Qm.any())||(!Qf.any())||(!wm.any())||(!wf.any())){
                //TODO offline_err提示使用者，增加offline跑的次数
                //FIXME 有bug
                if(len == begin_len){
                    cout<<"First offline is wrong!"<<endl;
                    cout<<"use next-step data to try again!"<<endl;
                    cout<<"and lose first-step(0-50) data!"<<endl;
                    begin_len  +=  WINDOW_STEP;
                    cout<<"offline begin_len is: "<<begin_len<<endl;
                }
                else
                {
                    cout<<"offline Qm, wm, Qf, wf error!"<<endl;
                    cout<<"use next-step data to try again!"<<endl;
                }
                len  +=  WINDOW_STEP;
                k += 1;
                offline_wrong_num +=1;
                offline_err = 0;
                offline_on  = 1001;
                offline_on_before = offline_on;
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
        if(offline_wrong_num){
            len  -=  WINDOW_STEP*offline_wrong_num;
            k -= offline_wrong_num;
            offline_wrong_num = 0;
        }
        MatrixXf ECG1=ECG.middleRows(WINDOW_STEP*(k-on_k),WINDOW_SIZE);
        offline_on_before = offline_on;
        ///在线
        online(fs, R_DELAY, ECG1, Qm, wm, Qf, wf, Semf, Sem, Sef, qrsM, qrsf,offline_on,mhr,fhr,larger,ontime,num_m,num_f,RRm,RRf);
        if (offline_on>1000){
            continue;
        }
///未用上函数     parm_out(qrsM.cast<float>(), qrsf, RRm, RRf, mhr, fhr);
#ifdef MAIN_LOG_ON
        cout<<"before Sef_step is right!"<<endl;
#endif
        if(offline_on_before == offline_on){
            ///对心电波形，取步长内的数据
            ///注意此处，如果online里用了插值函数，即对数据进行扩展，则频率为采样频率的两倍，时间轴需注意
            ////这里如果offline一直报错，将导致max(len-last_len,WINDOW_SIZE)中可能只能取到WINDOW_SIZE长度
            ////例如中间连续offline报错，数据将一直后移
            ///此次数据段长度
            if(len==data_length){
                data_step = ECG_OUT+1;
            }
            else{
                data_step = WINDOW_STEP * (online_wrong_num+1);
            }
            ///截取数据
            Sem_step  = Sem.middleRows(ECG_OUT - WINDOW_STEP*online_wrong_num,data_step);
            Sef_step  = Sef.middleRows(ECG_OUT - WINDOW_STEP*online_wrong_num,data_step);
            Semf_step = Semf.middleRows(ECG_OUT - WINDOW_STEP*online_wrong_num,data_step);
            ///输出数据
            Ecg_m.middleRows(last_len ,data_step) = Sem_step;
            Ecg_f.middleRows(last_len ,data_step) = Sef_step;
            Ecg_mf.middleRows(last_len,data_step) = Semf_step;
#ifdef MAIN_LOG_ON
            //                cout<<"Sef_step.size():"<<Sef_step.rows()<<" * "<<Sef_step.cols()<<endl;
//                cout<<"Sem_step.size():"<<Sem_step.rows()<<" * "<<Sem_step.cols()<<endl;
//                cout<<"Semf_step.size():"<<Semf_step.rows()<<" * "<<Semf_step.cols()<<endl;
        cout<<"after Sef_step is right!"<<endl;
#endif
            cout<<"第 "<<len-WINDOW_SIZE<<" 到 "<<len<<" 长度中：："<<endl;
            cout<<"母亲心率：："<<mhr<<endl;
            cout<<"胎儿心率：："<<fhr<<endl;
            if(show_QRS){
                cout<<"母亲QRS位置：："<<qrsM.array()+len-WINDOW_SIZE<<endl;
                cout<<"胎儿QRS位置：："<<qrsf.array()+len-WINDOW_SIZE<<endl;
            }
            qrsM.resize(0,0);
            qrsf.resize(0,0);
            last_len += WINDOW_STEP * (online_wrong_num+1);
            online_wrong_num = 0;
        }
        else{
            online_wrong_num += 1;
        }
        ///按照步长移动
        len      += WINDOW_STEP;
        k  +=  1;
    }
    loadpath = "F:/m.txt";
    file_output(loadpath,Ecg_m);
    loadpath = "F:/f.txt";
    file_output(loadpath,Ecg_f);
    loadpath = "F:/mf.txt";
    file_output(loadpath,Ecg_mf);
    double finish   = clock();
    double duration = (double)(finish - start) / CLOCKS_PER_SEC;
    printf("offline time is %f seconds\n", offtime);
    printf("online time is %f seconds\n", ontime);
    printf("all time is %f seconds\n", duration);
#endif
}
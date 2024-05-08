//
// Created by JasonChen on 2024/3/19.
//

#include "live_worker.h"
LiveWorker::LiveWorker() {
#ifdef USE_LOCAL_THREAD
    live_worker = new std::thread(&LiveWorker::main_job, this) ;
#endif
    p_training_parameter_queue = nullptr;
}

LiveWorker::~LiveWorker(){
    // FIXME: stop thread
//    delete live_worker ;
}

void LiveWorker::start() {
#ifdef USE_LOCAL_THREAD
    if (nullptr != live_worker){
        live_worker->detach() ;
    }
#else
    main_job() ;
#endif
}

void LiveWorker::setTrainingParameterQueue(BlockingQueue<TrainingParameter> *queue) {
    p_training_parameter_queue  = queue ;
}

void LiveWorker::setLiveDataQueue(BlockingQueue<WorkData> *queue) {
    p_live_data_queue = queue ;
}

void LiveWorker::main_job() {
    // FIXME: how to attach jvm??
#if ANDROID
    pthread_setname_np(pthread_self(), "live_worker") ;
#endif
    while (true){
//        DEBUG("main_job") ;
        if (nullptr == p_live_data_queue){
            continue;
        }
        WorkData w = p_live_data_queue->pop() ;
        MatrixXf item = w.getData() ;
//        DEBUG(" online queue size:" <<p_live_data_queue->size()) ;// 队列的大小,0 ~10 之间，超过50++++
        if (nullptr == p_training_parameter_queue ){
            continue;
        }



        if (!p_training_parameter_queue->empty()){
            TrainingParameter parameter = p_training_parameter_queue->pop() ;
            live_parameter = parameter ;
        }else{
        }
//        DEBUG(" check parameter in online") ;
        if (!live_parameter.is_valid()){
            continue;
        }

        int fs = FS ;
        ///母亲、胎儿和混合心电信号的步长输出
        ///混合心电信号的窗长输出
        MatrixXf Semf = MatrixXf::Zero(WINDOW_SIZE,1);// n*1
        ///母亲心电信号的窗长输出
        MatrixXf Sem  = MatrixXf::Zero(WINDOW_SIZE,1); // n*1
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

        string cache_dir = concat_path(get_current_process_path(),4 ,"..","live","cache","online") ;
        if (!folder_exist(cache_dir)){
            make_dir(cache_dir) ;
        }
        auto now = std::chrono::system_clock::now();
        auto now_ms = std::chrono::time_point_cast<std::chrono::milliseconds>(now);
        string timestamp_ms = to_string(now_ms.time_since_epoch().count());
        string online_file_name = timestamp_ms+(".online.dataset.txt") ;
        string online_file_path = concat_path(cache_dir,1,online_file_name.c_str()) ;
        DEBUG("online_file_name:" << online_file_name) ;
        ofstream out(online_file_path) ;
        if (out.is_open()){
            out << item  ;
            out.close() ;
        }

        string Qm_file_name = timestamp_ms+(".online.Qm.txt") ;
        string Qm_file_path = concat_path(cache_dir,1,Qm_file_name.c_str()) ;
        DEBUG("online_Qm_file_name:" << Qm_file_name) ;
        ofstream Qm_out(Qm_file_path) ;
        if (Qm_out.is_open()){
            Qm_out << live_parameter.getQm()  ;
            Qm_out.close() ;
        }

        string Wm_file_name = timestamp_ms+(".online.Wm.txt") ;
        string Wm_file_path = concat_path(cache_dir,1,Wm_file_name.c_str()) ;
        DEBUG("online_Wm_file_name:" << Wm_file_name) ;
        ofstream Wm_out(Wm_file_path) ;
        if (Wm_out.is_open()){
            Wm_out << live_parameter.getWm()  ;
            Wm_out.close() ;
        }

        string Qf_file_name = timestamp_ms+(".online.Qf.txt") ;
        string Qf_file_path = concat_path(cache_dir,1,Qf_file_name.c_str()) ;
        DEBUG("online_Qf_file_name:" << Qf_file_name) ;
        ofstream Qf_out(Qf_file_path) ;
        if (Qf_out.is_open()){
            Qf_out << live_parameter.getQf()  ;
            Qf_out.close() ;
        }

        string Wf_file_name = timestamp_ms+(".online.Wf.txt") ;
        string Wf_file_path = concat_path(cache_dir,1,Wf_file_name.c_str()) ;
        DEBUG(
                " online_Qf_file_name:" << Wf_file_name
                <<
                " offline_on:" << offline_on
                <<
                " mhr:" << mhr
                <<
                " fhr:" << fhr
                <<
                " getLarger:" << live_parameter.getLarger()
                <<
                " ontime:" << ontime
                <<
                " getNumM:" << live_parameter.getNumM()
                <<
                " getNumF:" << live_parameter.getNumF()
                ) ;
        ofstream Wf_out(Wf_file_path) ;
        if (Wf_out.is_open()){
            Wf_out << live_parameter.getWf()  ;
            Wf_out.close() ;
        }

        string other_str  ;
        other_str.append(" online_Qf_file_name:").append(Wf_file_name)
        .append(" offline_on:").append(to_string(offline_on))
        .append(" mhr:").append(to_string(mhr))
        .append(" fhr:").append(to_string(fhr))
        .append(" getLarger:").append(to_string(live_parameter.getLarger()))
        .append(" ontime:").append(to_string(ontime))
        .append(" getNumM:" ).append(to_string(live_parameter.getNumM()))
        .append(" getNumF:").append(to_string(live_parameter.getNumF())) ;
        string other_file_name = timestamp_ms+(".online.other.txt") ;
        string other_file_path = concat_path(cache_dir,1,other_file_name.c_str()) ;
        ofstream other_out(other_file_path) ;
        if (other_out.is_open()){
            other_out << other_str  ;
            other_out.close() ;
        }

        online(
                fs, R_DELAY, item,
                live_parameter.getQm(), live_parameter.getWm(), live_parameter.getQf(), live_parameter.getWf(),
                Semf, Sem, Sef, qrsM, qrsf,offline_on,mhr,fhr,
                live_parameter.getLarger(),ontime,
                live_parameter.getNumM(),live_parameter.getNumF());
    }
}
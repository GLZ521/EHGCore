//
// Created by JasonChen on 2024/3/19.
//

#include "training_worker.h"

TrainingWorker::TrainingWorker() {
#ifdef USE_LOCAL_THREAD
    training_main_worker = new std::thread(&TrainingWorker::main_job, this) ;
#endif
//    training_helper_worker = new std::thread(&TrainingWorker::helper_job, this) ;
//    training_sample_size = 0 ;
    numbers_of_channels = CHANNELS ;
//    train_size = OFF_WINDOW_SIZE_K ;
    is_training_done.store(true) ;
//    last_offline_time = 0 ;
}

TrainingWorker::~TrainingWorker() {
    // FIXME: stop thread
#ifdef USE_LOCAL_THREAD
    delete training_main_worker ;
#endif
}

void TrainingWorker::start() {
#ifdef USE_LOCAL_THREAD
    if (nullptr != training_main_worker){
        training_main_worker->detach() ;
    }

//    if (nullptr != training_helper_worker){
//        training_helper_worker->detach() ;
//    }
#else
    main_job() ;
#endif

}

void TrainingWorker::setTrainingDataQueue(BlockingQueue<WorkData> *queue) {
    p_training_data_queue = queue;
}

void TrainingWorker::setTrainingParameterQueue(BlockingQueue<TrainingParameter> *queue) {
    p_training_parameter_queue  = queue ;
}

void TrainingWorker::setChannelNumbers(int chs){
    numbers_of_channels = chs ;
}

bool TrainingWorker::isTrainingDone() {
    return is_training_done.load() ;
}

void TrainingWorker::main_job() {
#if ANDROID
    pthread_setname_np(pthread_self(), "training_worker") ;
#endif
    while (true){
        if (nullptr == p_training_data_queue){
            continue;
        }
        WorkData work_data =  p_training_data_queue->pop() ;
        MatrixXf data_set = work_data.getData() ;
        if (!data_set.any()){
            continue;
        }
        if (!is_training_done.load()){
            continue;
        }
//        if ((time(0) - last_offline_time) <  20 ){
//            continue;
//        }
        DEBUG("start offline：" << p_training_data_queue->size() ) ;
        string cache_dir = concat_path(get_current_process_path(),4 ,"..","live","cache","offline") ;
        if (!folder_exist(cache_dir)){
            DEBUG(" mkdir:" << cache_dir) ;
            make_dir(cache_dir) ;
        }

        auto now = std::chrono::system_clock::now();
        auto now_ms = std::chrono::time_point_cast<std::chrono::milliseconds>(now);
        string timestamp_ms = to_string(now_ms.time_since_epoch().count());
        string offline_file_name = timestamp_ms.append(".offline.txt") ;
        string offline_file_path = concat_path(cache_dir,1,offline_file_name.c_str()) ;
        DEBUG("offline_file_path:" << offline_file_path) ;
        ofstream out(offline_file_path) ;
        if (out.is_open()){
            out << data_set  ;
            out.close() ;
        }

        int num_m=0,num_f=0;
        MatrixXf wm,wf,Qm(numbers_of_channels*(2*R_DELAY+1),numbers_of_channels*(2*R_DELAY+1)),Qf(numbers_of_channels*(2*R_DELAY+1),numbers_of_channels*(2*R_DELAY+1));
        int offline_err = 0;
        float larger = 0;
        double offtime = 0;
        int fs = FS ;
        is_training_done.store(false) ;
        offline(fs, R_DELAY, data_set, Qm, wm, Qf, wf,offline_err,larger,offtime,num_m,num_f);
        is_training_done.store(true) ;
//        last_offline_time = time(0) ;

        if (0 != offline_err){
            continue;
        }

        if (nullptr == p_training_parameter_queue){
            continue;
        }
        TrainingParameter parameter ;
        parameter.setWm(wm) ;
        parameter.setWf(wf) ;
        parameter.setQm(Qm) ;
        parameter.setQf(Qf) ;
        parameter.setLarger(larger) ;
        parameter.setNumF(num_f) ;
        parameter.setNumM(num_m) ;
        p_training_parameter_queue->push(parameter) ;
    }
}

#if 0
void TrainingWorker::helper_job(){
    while (true){
        MatrixXf data_set = training_helper_data_queue.pop() ;
        if (!data_set.any()){
            continue;
        }
        int num_m=0,num_f=0;
        MatrixXf wm,wf,Qm(numbers_of_channels*(2*R_DELAY+1),numbers_of_channels*(2*R_DELAY+1)),Qf(numbers_of_channels*(2*R_DELAY+1),numbers_of_channels*(2*R_DELAY+1));
        int offline_err = 0;
        float larger = 0;
        double offtime = 0;
        int fs = FS ;
        is_training_done.store(false) ;
        offline(fs, R_DELAY, data_set, Qm, wm, Qf, wf,offline_err,larger,offtime,num_m,num_f);
        is_training_done.store(true) ;
        if (nullptr == p_training_parameter_queue){
            continue;
        }
        TrainingParameter parameter ;
        parameter.setWm(wm) ;
        parameter.setWf(wf) ;
        parameter.setQm(Qm) ;
        parameter.setQf(Qf) ;
        parameter.setLarger(larger) ;
        parameter.setNumF(num_f) ;
        parameter.setNumM(num_m) ;
        p_training_parameter_queue->push(parameter) ;
    }
}
#endif






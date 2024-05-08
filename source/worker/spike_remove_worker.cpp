//
// Created by JasonChen on 2024/3/19.
//

#include "spike_remove_worker.h"


SpikeRemoveWorker::SpikeRemoveWorker() {
#ifdef USE_LOCAL_THREAD
    spike_worker = new std::thread(&SpikeRemoveWorker::main_job, this) ;
#endif
    train_size = OFF_WINDOW_SIZE_K ;
    numbers_of_channels = CHANNELS ;
}


void SpikeRemoveWorker::start() {
#ifdef USE_LOCAL_THREAD
    if (nullptr != spike_worker){
        spike_worker->detach() ;
    }
#else
    main_job() ;
#endif
}

void SpikeRemoveWorker::setSpikeDataQueue(BlockingQueue<WorkData> *queue) {
    p_spike_data_queue = queue ;
}


void SpikeRemoveWorker::setTrainingDataQueue(BlockingQueue<WorkData> *queue) {
    p_training_data_queue = queue;
}

void SpikeRemoveWorker::setLiveDataQueue(BlockingQueue<WorkData> *queue) {
    p_live_data_queue = queue ;
}

int android_train_times = 0 ;
void SpikeRemoveWorker::main_job() {
#if ANDROID
    pthread_setname_np(pthread_self(), "spike_remote_worker") ;
#endif
    while(true){
        if (nullptr == p_spike_data_queue){
            continue;
        }
        WorkData work_data = p_spike_data_queue->pop() ;
        MatrixXf item = work_data.getData() ;
        int fs = FS ;
        int offline_on = 0;
        MatrixXf X    =   FecgImpArtCanc(item,fs,offline_on);
//        DEBUG(p_spike_data_queue->size()) ;
        if (offline_on){
            cout << " FecgImpArtCanc have some error" << endl ;
            continue;
        }
        WorkData queue_data ;
        queue_data.setData(X) ;
        queue_data.setWin(work_data.getWin()) ;
        if (nullptr != p_live_data_queue){
            p_live_data_queue->push(queue_data) ;
        }

        if (nullptr == p_training_data_queue){
            continue;
        }
        if (android_train_times > 0){
            continue;
        }

        int single_channel_size = X.rows() ;
        training_data_set.conservativeResize(training_sample_size + single_channel_size, numbers_of_channels) ;
        for (int i = training_sample_size; i < training_sample_size + single_channel_size; ++i) {
            for (int j = 0; j < numbers_of_channels; ++j) {
                training_data_set(i,j) = X(i-training_sample_size,j) ;
            }
        }
//        training_data_set.block(training_sample_size,0,single_channel_size,numbers_of_channels) = X ;
        training_sample_size += single_channel_size  ;
        if (training_sample_size >=train_size){
            // 开始训练
            WorkData train_work_data  ;
            train_work_data.setWin(work_data.getWin()) ;
            train_work_data.setData(training_data_set) ;
            if (0 == p_training_data_queue->size()) {
                p_training_data_queue->push(train_work_data);
            }
            training_sample_size = 0 ;
            training_data_set = MatrixXf::Zero(0,0);
            android_train_times++ ;
        }

    }
}
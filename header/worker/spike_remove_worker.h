//
// Created by JasonChen on 2024/3/19.
//

#ifndef ALGORITHM_SPIKE_REMOVE_WORKER_H
#define ALGORITHM_SPIKE_REMOVE_WORKER_H
#include "worker_data.h"
#include "blocking_queue.h"
#include "thread"
#include "FecgImpArtCanc.h"
#include "constant.h"

class SpikeRemoveWorker {
public:
    SpikeRemoveWorker() ;
    void start() ;

    void setTrainingDataQueue(BlockingQueue<WorkData> *queue);
    void setLiveDataQueue(BlockingQueue<WorkData> *queue) ;
    void setSpikeDataQueue(BlockingQueue<WorkData> *queue) ;
private:
#ifdef USE_LOCAL_THREAD
    std::thread *spike_worker = nullptr;
#endif
    BlockingQueue<WorkData> *p_spike_data_queue= nullptr  ;
    BlockingQueue<WorkData> *p_training_data_queue = nullptr;
    BlockingQueue<WorkData> *p_live_data_queue= nullptr  ;

    MatrixXf training_data_set =  MatrixXf::Zero(0,0);
    int training_sample_size = 0 ;
    int train_size  ;
    int numbers_of_channels  ;
private:
    void main_job() ;
};


#endif //ALGORITHM_SPIKE_REMOVE_WORKER_H

//
// Created by JasonChen on 2024/3/19.
//

#ifndef ALGORITHM_LIVE_WOKER_H
#define ALGORITHM_LIVE_WOKER_H
#include "training_parameter.h"
#include "blocking_queue.h"
#include "thread"
#include "constant.h"
#include "online.h"
#include "worker_data.h"


class LiveWorker {
public:
    LiveWorker() ;
    virtual ~LiveWorker();
    void setTrainingParameterQueue(BlockingQueue<TrainingParameter> *queue) ;
    void setLiveDataQueue(BlockingQueue<WorkData> *queue) ;
    void start() ;

private:
#ifdef USE_LOCAL_THREAD
    std::thread *live_worker = nullptr;
#endif
    BlockingQueue<TrainingParameter> *p_training_parameter_queue ;
    BlockingQueue<WorkData> *p_live_data_queue= nullptr  ;
    TrainingParameter live_parameter ;
private:
    void main_job() ;
};


#endif //ALGORITHM_LIVE_WOKER_H

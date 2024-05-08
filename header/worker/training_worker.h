//
// Created by JasonChen on 2024/3/19.
//

#ifndef ALGORITHM_TRAINING_WORKER_H
#define ALGORITHM_TRAINING_WORKER_H

#include "thread"
#include "blocking_queue.h"
#include "constant.h"
#include "Eigen/Core"
#include "Eigen/Dense"
using namespace Eigen;
#include "offline.h"
#include "atomic"
#include "training_parameter.h"
#include "worker_data.h"
#include "constant.h"
#include "file_utils.h"


class TrainingWorker {
public:
    TrainingWorker();

    virtual ~TrainingWorker();
    void start() ;

    void setTrainingDataQueue(BlockingQueue<WorkData> *queue);
    void setTrainingParameterQueue(BlockingQueue<TrainingParameter> *queue) ;
    void setChannelNumbers(int chs) ;
    bool isTrainingDone() ;
private:
#ifdef USE_LOCAL_THREAD
    std::thread *training_main_worker = nullptr;
#endif
//    std::thread *training_helper_worker = nullptr;
//    BlockingQueue<MatrixXf> training_helper_data_queue  ;
    BlockingQueue<WorkData> *p_training_data_queue = nullptr;
    BlockingQueue<TrainingParameter> *p_training_parameter_queue ;
//    MatrixXf training_data_set =  MatrixXf::Zero(0,0);
//    int training_sample_size = 0 ;
    int numbers_of_channels  ;
//    int train_size  ;
    std::atomic<bool> is_training_done ;
private:
    void main_job() ;
//    void helper_job() ;
};


#endif //ALGORITHM_TRAINING_WORKER_H

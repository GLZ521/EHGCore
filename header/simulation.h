//
// Created by JasonChen on 2023/12/15.
//

#ifndef ALGORITHM_SIMULATION_H
#define ALGORITHM_SIMULATION_H
#include <file_utils.h>
#include <emg_data.h>
#include "Eigen/Dense"
#include "offline.h"
#include "online.h"
#include "devicerawdata.h"
#include "thread"
#include "blocking_queue.h"
#include "atomic"
#include "training_parameter.h"
#include "worker_data.h"

void simulation() ;
#endif //ALGORITHM_SIMULATION_H

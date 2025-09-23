//
// Created by lidon on 2025/9/6.
//

#ifndef TEST_EIGEN_UCDETECTION_H
#define TEST_EIGEN_UCDETECTION_H
#include "Eigen/Dense"
#include <vector>
#include <string>
#include <sstream>
#include <iostream>
#include <iomanip>
#include "sort.h"
#include "mean.h"
#include "findc.h"


#define MIN_DURATION_LEN 30
#define MAX_DURATION_LEN 120

class UCResult{
private:
    std::vector<std::vector<std::string>>  uc_events_all;
    int num_uc_times = 0;
    float mean_duration = 0.0f;

public:
    UCResult() = default;
    ~UCResult() = default;
    void setUCoutputParam(std::vector<std::vector<std::string>> & uc_events_output, int num_uc_times_output, float mean_duration_output){
        this->uc_events_all=uc_events_output;
        this->num_uc_times=num_uc_times_output;
        this->mean_duration=mean_duration_output;
    }

    void UCDetection(MatrixXf & etoco,const int fs, const int start,const int end);

    const std::vector<std::vector<std::string>>& getUCEvents() const { return uc_events_all; }
    int getNumUC() const { return num_uc_times; }
    float getMeanDuration() const { return mean_duration; }
};





#endif //TEST_EIGEN_UCDETECTION_H

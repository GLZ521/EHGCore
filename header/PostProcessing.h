#ifndef SIGNAL_PROCESSOR_H
#define SIGNAL_PROCESSOR_H

// 必要的依赖头文件
#include "constant.h"          

//#include "header/constant.h"
// #include "core/common/logger.h" 
#include <Eigen/Dense>         
#include <vector>             
#include <algorithm>           


double calculateOverallAvgRR(const Eigen::MatrixXi &qrsf_all, int min_rr , int max_rr ) ;


void complementRecentRRIntervals(Eigen::MatrixXi &qrsf_all,
                                 int new_points_count,
                                 int ideal_interval,
                                 int min_interval,
                                 int type);


std::vector<int> cleanSpikeSequence(const std::vector<int> &spikes,
                                    const int min,
                                    const int max,
                                    const int val,
                                    const int ideal);


int filterAndAppendQRS(const Eigen::MatrixXi &qrsf,
                       Eigen::MatrixXi &qrsf_all,
                       int last_len,
                       int online_wrong_num,
                       int data_step,
                       int new_size,
                       int type);

int filterAndAppendQRS1(const Eigen::MatrixXi &qrsf,
                       Eigen::MatrixXi &qrsf_all,
                       int last_len,
                       int online_wrong_num,
                       int data_step,
                       int new_size,
                       int type);


Eigen::MatrixXf calculateWindowedRMSColumnStyleFloat(const Eigen::MatrixXf &signals,
                                                     int window_size,
                                                     float overlap);


int findTargetQRSReverse(const Eigen::MatrixXi &qrsf_all, int last_qrsf);


Eigen::MatrixXf buildStandardTemplate(const Eigen::MatrixXf &ar,
                                        int fs, float window_ms) ;

#endif // SIGNAL_PROCESSOR_H
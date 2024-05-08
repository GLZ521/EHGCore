//
// Created by JasonChen on 2024/3/19.
//

#ifndef ALGORITHM_WORKER_DATA_H
#define ALGORITHM_WORKER_DATA_H
#include "Eigen/Core"
#include "Eigen/Dense"
using namespace Eigen;
class WorkData{
public:
    WorkData() {};
    void setData(MatrixXf data){
        this->item = data ;
    }
    void setWin(int w){
        this->win = w ;
    }
    MatrixXf getData(){
        return this->item ;
    }
    int getWin(){
        return this->win ;
    }
    WorkData &operator=( WorkData t) {
        this->item =t.getData() ;
        this->win = t.getWin() ;
        return *this ;
    };

private:
    MatrixXf item ;
    int win ;
};
#endif //ALGORITHM_WORKER_DATA_H

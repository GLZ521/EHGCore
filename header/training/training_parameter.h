//
// Created by JasonChen on 2024/3/14.
//

#ifndef ALGORITHM_TRAININGPARAMETER_H
#define ALGORITHM_TRAININGPARAMETER_H
#include "Eigen/Core"
#include "Eigen/Dense"
using namespace Eigen;

class TrainingParameter {
private:
    MatrixXf wm ;
    MatrixXf wf ;
    MatrixXf Qm  ;
    MatrixXf Qf  ;
    float larger ;
    int num_m = 0 ;
    int num_f = 0 ;
public:
    float getLarger() const;

    void setLarger(float larger);

    int getNumM() const;

    void setNumM(int numM);

    int getNumF() const;

    void setNumF(int numF);

public:
    TrainingParameter();

    const MatrixXf &getWm() const;

    void setWm(const MatrixXf &wm);

    const MatrixXf &getWf() const;

    void setWf(const MatrixXf &wf);

    const MatrixXf &getQm() const;

    void setQm(const MatrixXf &qm);
    const MatrixXf &getQf() const;
    void setQf(const MatrixXf &qf);

    TrainingParameter &operator=(const TrainingParameter t) ;

    bool is_valid() ;
};


#endif //ALGORITHM_TRAININGPARAMETER_H

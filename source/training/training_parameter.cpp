//
// Created by JasonChen on 2024/3/14.
//

#include "training_parameter.h"

const MatrixXf &TrainingParameter::getWm() const {
    return wm;
}

void TrainingParameter::setWm(const MatrixXf &wm) {
    TrainingParameter::wm = wm;
}

const MatrixXf &TrainingParameter::getWf() const {
    return wf;
}

void TrainingParameter::setWf(const MatrixXf &wf) {
    TrainingParameter::wf = wf;
}

const MatrixXf &TrainingParameter::getQm() const {
    return Qm;
}

void TrainingParameter::setQm(const MatrixXf &qm) {
    Qm = qm;
}

TrainingParameter::TrainingParameter() {
    wm = MatrixXf::Zero(1,1) ;
    wf = MatrixXf::Zero(1,1) ;
    Qm = MatrixXf::Zero(1,1) ;
    Qf = MatrixXf::Zero(1,1) ;
}

TrainingParameter &TrainingParameter::operator=(const TrainingParameter t) {
    setQf(t.getQf()) ;
    setWm(t.getWm()) ;
    setQm(t.getQm()) ;
    setWf(t.getWf()) ;
    setLarger(t.getLarger()) ;
    setNumF(t.getNumF()) ;
    setNumM(t.getNumM()) ;
    return *this ;
}

bool TrainingParameter::is_valid() {
    return (wm.any()) && (wf.any()) &&(Qm.any()) && (Qf.any()) ;
}

const MatrixXf &TrainingParameter::getQf() const {
    return Qf;
}

void TrainingParameter::setQf(const MatrixXf &qf) {
    Qf = qf;
}

float TrainingParameter::getLarger() const {
    return larger;
}

void TrainingParameter::setLarger(float larger) {
    TrainingParameter::larger = larger;
}

int TrainingParameter::getNumM() const {
    return num_m;
}

void TrainingParameter::setNumM(int numM) {
    num_m = numM;
}

int TrainingParameter::getNumF() const {
    return num_f;
}

void TrainingParameter::setNumF(int numF) {
    num_f = numF;
}

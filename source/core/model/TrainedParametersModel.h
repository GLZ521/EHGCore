 /// @file TrainedParametersModel.h
 /// @brief TrainedParametersModel 
 /// @createtime 2025-05-22

#ifndef TRAINEDPARAMETERSMODEL_H
#define TRAINEDPARAMETERSMODEL_H

#include "core/common/constant.h"
#include "Eigen/Dense"

DEFAULT_NAMESPACE_BEGIN

class TrainedParametersModel
{

    ADD_FIELD_DEFAULT_WITH_CONST_GETTER(Eigen::MatrixXf , Qm) ;
    ADD_FIELD_DEFAULT_WITH_CONST_GETTER(Eigen::MatrixXf , Wm) 
    ADD_FIELD_DEFAULT_WITH_CONST_GETTER(Eigen::MatrixXf , Qf) 
    ADD_FIELD_DEFAULT_WITH_CONST_GETTER(Eigen::MatrixXf , Wf) 
    ADD_FIELD_DEFAULT_WITH_CONST_GETTER(Eigen::MatrixXf , SemF) 
    ADD_FIELD_DEFAULT_WITH_CONST_GETTER(Eigen::MatrixXf , Sem) 
    ADD_FIELD_DEFAULT_WITH_CONST_GETTER(Eigen::MatrixXf , Sef) 
    ADD_FIELD_DEFAULT_WITH_CONST_GETTER(Eigen::MatrixXf , QrsM) 
    ADD_FIELD_DEFAULT_WITH_CONST_GETTER(Eigen::MatrixXf , Qrsf) 

    ADD_FIELD_DEFAULT_WITH_CONST_GETTER(int , NumM) 
    ADD_FIELD_DEFAULT_WITH_CONST_GETTER(int , NumF) 
    ADD_FIELD_DEFAULT_WITH_CONST_GETTER(int , Larger) 

} ;

DEFAULT_NAMESPACE_END

#endif
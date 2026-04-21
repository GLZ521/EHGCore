 /// @file SpikeInfoModel.h
 /// @brief SpikeInfoModel 
 /// @createtime 2025-05-22

#ifndef SPIKEINFOMODEL_H
#define SPIKEINFOMODEL_H
#include "core/common/constant.h"
#include <Eigen/Dense>


DEFAULT_NAMESPACE_BEGIN

class SpikeInfoModel{
public:
    SpikeInfoModel() = default ;
    SpikeInfoModel(const Eigen::MatrixXf &data,const int &size,const int &index) 
    :spikeInfo_(data),size_(size),index_(index) 
    {};
    
    void SetSpikeInfo(const Eigen::MatrixXf &data) {
        spikeInfo_ = data ;
    }
    void SetSize(const int &size) {
        size_ = size ;
    }
    void SetIndex(const int &index) {
        index_ = index ;
    }

    int GetSize() const {
        return size_ ;
    }
    int GetIndex() const {
        return index_ ;
    }

    Eigen::MatrixXf GetSpikeInfo() const {
        return spikeInfo_ ;
    }
private:
    Eigen::MatrixXf spikeInfo_;
    int size_ ;
    int index_ ;
} ;

DEFAULT_NAMESPACE_END

#endif
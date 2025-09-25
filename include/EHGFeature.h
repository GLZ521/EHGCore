 /// @file EHGFeature.h
 /// @brief EHGFeature 
 /// @createtime 2025-05-21

#ifndef EHGFEATURE_H
#define EHGFEATURE_H

#include <vector>
namespace FlexMatrix::Earth::Core{

class EHGFeature
{
public:
    EHGFeature() = default;
    ~EHGFeature() = default;

    void SetMotherHeartRate(int heartRate) { motherHeartRate_ = heartRate; }
    void SetFetalHeartRate(int heartRate) { fetalHeartRate_ = heartRate; }
    int GetMotherHeartRate() const { return motherHeartRate_; }
    int GetFetalHeartRate() const { return fetalHeartRate_; }
    void SetMECG(const std::vector<float> &mecg) { mecg_ = mecg; }
    void SetFECG(const std::vector<float> &fecg) { fecg_ = fecg; }
    const std::vector<float> &GetMECG() const { return mecg_; }
    const std::vector<float> &GetFECG() const { return fecg_; }
    void SetETOCOSignal(const std::vector<float> &etoco) { etoco_ = etoco; }
    const std::vector<float> &GetETOCOSignal() const { return etoco_; }
private:
    int motherHeartRate_;
    int fetalHeartRate_;
    std::vector<float>  mecg_ ;
    std::vector<float> fecg_ ;
    std::vector<float> etoco_ ;
} ;
}

#endif
 /// @file EHGFeature.h
 /// @brief EHGFeature 
 /// @createtime 2025-05-21

#ifndef EHGFEATURE_H
#define EHGFEATURE_H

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
private:
    int motherHeartRate_;
    int fetalHeartRate_;
} ;
}

#endif
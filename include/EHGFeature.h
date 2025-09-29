 /// @file EHGFeature.h
 /// @brief EHGFeature 
 /// @createtime 2025-05-21

#ifndef EHGFEATURE_H
#define EHGFEATURE_H

#include <memory>
#include <vector>
namespace FlexMatrix::Earth::Core{

enum class WarningType{
    FETAL_HRT, // 胎心上下限报警
    MOTHER_HRT, // 母心上下限报警
    FETAL_HRT_LOW_VARIABILITY, // 胎心低变异性
    FETAL_HRT_LOW_FAST, //胎心无变异的心动过速
    FETAL_HRT_VARIABILITY_WITH_DECELERATION , //胎心伴有减速的心动过速
    FETAL_HRT_SLOW,//胎心无变异的心动过缓
    FETAL_HRT_MULTIPLE_DECELERATION, // 胎心无变异的多发变异减速
    FETAL_HRT_REPEATED_LATE_DECELERATION, // 胎心无变异的反复性晚减
    FETAL_HRT_PROLONGED_DECELERATION, // 延长减速报警（新增）
    MATERNAL_FETAL_HRT_CLOSE_WITH_PROLONGED_DECELERATION, // 母胎心率接近伴延长减速（新增）
} ;

class WarningParameter{
public:
    virtual ~WarningParameter() = 0 ;
} ;

inline WarningParameter::~WarningParameter() {} 

class WarningMotherHRTParameter : public WarningParameter
{
public:
    WarningMotherHRTParameter(const bool &isLimitWaring)
    : isLimitWarning_(isLimitWaring)
    {} ;
    virtual ~WarningMotherHRTParameter(){} ;
private:
    bool isLimitWarning_ = false ;

} ;

class WarningFetalHRTParameter : public WarningMotherHRTParameter
{
public:
    WarningFetalHRTParameter(const bool &isLimitWaring)
    : WarningMotherHRTParameter(isLimitWaring)
    {} ;

    virtual ~WarningFetalHRTParameter(){} ;
} ;

class WaringFeature{

public:
    WaringFeature(const WarningType warnType,const bool &isWaring = false) 
    :waringType_(warnType),isWarining_(isWaring)
    {} ;

    WarningType GetWaringType()
    {
        return waringType_ ;
    }

    void SetWarningParameter(const std::shared_ptr<WarningParameter> &parameter){
        waringDetail_ = parameter ;
    }

    void SetIsWarning(const bool &isWarning){
        isWarining_ = isWarning ;
    }
private:
    WarningType waringType_ ;
    bool isWarining_ ;
    std::shared_ptr<WarningParameter>  waringDetail_ ;
} ;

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
    void SetFilteredSignal(const std::vector<float> &filt_signal) { filt_signal_ = filt_signal; }
    const std::vector<float> &GetFilteredSignal() const { return filt_signal_; }
    

    void SetWaning(const std::vector<WaringFeature> &waning) { warning_ = waning; }
    const std::vector<WaringFeature> &GetWaning() const { return warning_; }
private:
    int motherHeartRate_;
    int fetalHeartRate_;
    std::vector<float>  mecg_ ;
    std::vector<float> fecg_ ;
    std::vector<float> etoco_ ;
    std::vector<float> filt_signal_; 

    std::vector<WaringFeature> warning_ ;
} ;
}

#endif
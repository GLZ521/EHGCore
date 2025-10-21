/// @file EHGFeature.h
/// @brief EHGFeature 
/// @createtime 2025-05-21

#ifndef EHGFEATURE_H
#define EHGFEATURE_H

#include <memory>
#include <vector>
#include "TemplateEnumConstant.h"
#include <unordered_map>
#include <string>  
namespace FlexMatrix::Earth::Core{

#define WARNING_TYPE_ENUM(X) \
X(WarningType,FETAL_HRT)  \
X(WarningType,MOTHER_HRT) \
X(WarningType,FETAL_HRT_LOW_VARIABILITY) \
X(WarningType,FETAL_HRT_LOW_FAST) \
X(WarningType,FETAL_HRT_LOW_SLOW) \
X(WarningType,FETAL_HRT_VARIABILITY_WITH_DECELERATION) \
X(WarningType,FETAL_HRT_SLOW) \
X(WarningType,FETAL_HRT_MULTIPLE_DECELERATION) \
X(WarningType,FETAL_HRT_REPEATED_LATE_DECELERATION) \
X(WarningType,FETAL_HRT_PROLONGED_DECELERATION) \
X(WarningType,MATERNAL_FETAL_HRT_CLOSE_WITH_PROLONGED_DECELERATION) \

// enum class WarningType{
//     FETAL_HRT, // 胎心上下限报警
//     MOTHER_HRT, // 母心上下限报警
//     FETAL_HRT_LOW_VARIABILITY, // 胎心低变异性
//     FETAL_HRT_LOW_FAST, //胎心无变异的心动过速
//     FETAL_HRT_VARIABILITY_WITH_DECELERATION , //胎心伴有减速的心动过速
//     FETAL_HRT_SLOW,//胎心无变异的心动过缓
//     FETAL_HRT_MULTIPLE_DECELERATION, // 胎心无变异的多发变异减速
//     FETAL_HRT_REPEATED_LATE_DECELERATION, // 胎心无变异的反复性晚减
//     FETAL_HRT_PROLONGED_DECELERATION, // 延长减速报警（新增）
//     MATERNAL_FETAL_HRT_CLOSE_WITH_PROLONGED_DECELERATION, // 母胎心率接近伴延长减速（新增）
// } ;
DEFINE_ENUM_WITH_STRINGS(WarningType, WARNING_TYPE_ENUM) ;

class WarningParameter{
public:
    virtual ~WarningParameter() = 0 ;
} ;

inline WarningParameter::~WarningParameter() {} 

class WarningMotherHRTParameter : public WarningParameter
{
public:
    WarningMotherHRTParameter(const bool &isLowLimitWaring)
    : isLowLimitWarning_(isLowLimitWaring)
    {} ;
    virtual ~WarningMotherHRTParameter(){} ;
    bool IsLowLimitWarning() const {
        return isLowLimitWarning_ ;
    }
private:
    bool isLowLimitWarning_ = false ;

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

    // 通用模板方法，返回指定类型的 shared_ptr
    template<typename T>
    std::shared_ptr<T> GetWarningDetailAs() const {
        return std::dynamic_pointer_cast<T>(waringDetail_);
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
    // void SetFilteredSignal(const std::vector<float> &filt_signal) { filt_signal_ = filt_signal; }
    // const std::vector<float> &GetFilteredSignal() const { return filt_signal_; }
    void SetEHGSignal(const std::vector<float> &ehg) { ehgData_ = ehg; }
    const std::vector<float> &GetEHGSignal() const { return ehgData_; }

    void SetWaning(const std::vector<WaringFeature> &waning) { warning_ = waning; }
    const std::vector<WaringFeature> &GetWaning() const { return warning_; }
    
    void SetETOCOStrength(const float eTOCOStrength){
        eTOCOStrength_ = eTOCOStrength ;
    }

    float GetETOCOStrength()
    {
        return eTOCOStrength_ ;
    }

private:
    int motherHeartRate_;
    int fetalHeartRate_;
    std::vector<float>  mecg_ ;
    std::vector<float> fecg_ ;
    std::vector<float> etoco_ ;
    std::vector<float> ehgData_; 

    std::vector<WaringFeature> warning_ ;

    float eTOCOStrength_ = -1 ;
} ;
}

#endif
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
X(WarningType,HEARTBEAT_STOP)  \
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

struct UCEvent {
    float startTime;      // 开始时间 (秒)
    float endTime;        // 结束时间 (秒)
    float duration;       // 持续时间 (秒)
    float averageStrength;// 平均强度
};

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
    bool GetIsWarning(){
        return isWarining_ ;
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
    void SetQrsf(const std::vector<int> &qrsf) { qrsf_ = qrsf; }
    const std::vector<int> GetQrsf() { return qrsf_ ; }
    void SetL_B_(int L_B){L_B_ = L_B;}
    int GetMotherHeartRate() const { return motherHeartRate_; }
    int GetFetalHeartRate() const { return fetalHeartRate_; }
    void SetMECG(const std::vector<float> &mecg) { mecg_ = mecg; }
    void SetFECG(const std::vector<float> &fecg) { fecg_ = fecg; }
    const std::vector<float> &GetMECG() const { return mecg_; }
    const std::vector<float> &GetFECG() const { return fecg_; }

    // -------- offline-sliding 输出字段 --------
    void SetQrsMaternal(const std::vector<int> &qrsM) { qrsM_ = qrsM; }
    const std::vector<int> &GetQrsMaternal() const { return qrsM_; }

    void SetFhrCurve(const std::vector<float> &fhr) { fhrCurve_ = fhr; }
    const std::vector<float> &GetFhrCurve() const { return fhrCurve_; }

    void SetFhrTimeAxis(const std::vector<float> &t) { fhrTimeAxis_ = t; }
    const std::vector<float> &GetFhrTimeAxis() const { return fhrTimeAxis_; }

    void SetMhrFromQrs(float mhr) { mhrFromQrs_ = mhr; }
    float GetMhrFromQrs() const { return mhrFromQrs_; }

    void SetFhrFromQrs(float fhr) { fhrFromQrs_ = fhr; }
    float GetFhrFromQrs() const { return fhrFromQrs_; }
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
    void AddUCEvent(const UCEvent& event) { ucEvents_.push_back(event); }
    const std::vector<UCEvent>& GetUCEvents() const { return ucEvents_; }
    // 添加实时状态接口（用于 main 函数判断当前是否正在宫缩）
    void SetInContraction(bool in) { isInContraction_ = in; }
    bool IsInContraction() const { return isInContraction_; }
    // 激活成像特征 (Activation Features)
    // 存储 16 个电极通道的归一化激活度 (0.0 ~ 1.0)
    // 用于前端进行 2D/3D 插值渲染热力图
    void SetActivationFeatures(const std::vector<float>& features) { 
        activationFeatures_ = features; 
    }
    
    const std::vector<float>& GetActivationFeatures() const { 
        return activationFeatures_; 
    }
    //评分数据
    // 基础评分指标
    void SetBaselineHR(double value) { baselineHR_ = value; }
    double GetBaselineHR() const { return baselineHR_; }
    
    void SetAmplitude(double value) { amplitude_ = value; }
    double GetAmplitude() const { return amplitude_; }
    
    void SetOscillationFreq(double value) { oscillationFreq_ = value; }
    double GetOscillationFreq() const { return oscillationFreq_; }
    
    // 减速事件计数
    void SetEarlyDeceleration(int count) { earlyDeceleration_ = count; }
    int GetEarlyDeceleration() const { return earlyDeceleration_; }
    
    void SetLateDeceleration(int count) { lateDeceleration_ = count; }
    int GetLateDeceleration() const { return lateDeceleration_; }
    
    void SetVariableDeceleration(int count) { variableDeceleration_ = count; }
    int GetVariableDeceleration() const { return variableDeceleration_; }
    
    void SetProlongedDeceleration(int count) { prolongedDeceleration_ = count; }
    int GetProlongedDeceleration() const { return prolongedDeceleration_; }
    
    void SetUnclassifiedDeceleration(int count) { unclassifiedDeceleration_ = count; }
    int GetUnclassifiedDeceleration() const { return unclassifiedDeceleration_; }
    
    // 胎动相关指标
    void SetFetalMovementFreq(double value) { fetalMovementFreq_ = value; }
    double GetFetalMovementFreq() const { return fetalMovementFreq_; }
    
    void SetFetalMovementAccelerationScore(double value) { fetalMovementAccelerationScore_ = value; }
    double GetFetalMovementAccelerationScore() const { return fetalMovementAccelerationScore_; }
    
    // 加速相关指标
    void SetAccelerationType(int type) { accelerationType_ = type; }
    int GetAccelerationType() const { return accelerationType_; }
    
    void SetMaxAccelerationDuration(double duration) { maxAccelerationDuration_ = duration; }
    double GetMaxAccelerationDuration() const { return maxAccelerationDuration_; }
    
    void SetMaxAccelerationMagnitude(double magnitude) { maxAccelerationMagnitude_ = magnitude; }
    double GetMaxAccelerationMagnitude() const { return maxAccelerationMagnitude_; }
    
    void SetAccelerationFreq(double freq) { accelerationFreq_ = freq; }
    double GetAccelerationFreq() const { return accelerationFreq_; }

    void SetToCTime(int ToCo_time) { ToCo_time_ = ToCo_time; }
    int GetToCTime() const { return ToCo_time_; }
    
    // 总分
    void SetTotalScore(int score) { totalScore_ = score; }
    int GetTotalScore() const { return totalScore_; }

    void SetMotherHRTAccDel(const int accDel)
    {
        motherHRTAccDel_ = accDel ;
    }
    int GetMotherHRTAccDel(){
        return motherHRTAccDel_ ;
    }

    void SetFetalHRTAccDel(const int accDel)
    {
        fetalHRTAccDel_ = accDel ;
    }
    int GetFetalHRTAccDel(){
        return fetalHRTAccDel_ ;
    }
private:
    int motherHeartRate_{-1};
    int fetalHeartRate_{-1};
    std::vector<float>  mecg_ ;
    std::vector<float> fecg_ ;
    std::vector<float> etoco_ ;
    std::vector<float> filt_signal_; 
    std::vector<float> ehgData_; 
    std::vector<int>  qrsf_ ;
    float eTOCOStrength_ = -1 ;
    std::vector<WaringFeature> warning_ ;
    int L_B_ = 1;
    int ToCo_time_ = 0 ;

    // -------- offline-sliding 输出字段 --------
    std::vector<int> qrsM_;               // 全局母亲QRS位置
    std::vector<float> fhrCurve_;         // FHR曲线 (4Hz 栅格)
    std::vector<float> fhrTimeAxis_;      // FHR时间轴 (秒)
    float mhrFromQrs_ = 0.0f;            // 从母亲QRS计算的中位心率
    float fhrFromQrs_ = 0.0f;            // 从胎儿QRS计算的中位心率

    // 新增：激活特征数组 (通常 size 为 16)
    std::vector<float> activationFeatures_;
    // 是否宫缩
    std::vector<UCEvent> ucEvents_;
    bool isInContraction_ = false;
    //评分数据
    // 基础评分指标
    double baselineHR_ = 0.0;          // 基线心率   -> 心率基线
    double amplitude_ = 0.0;            // 摆动幅度  -> 变动幅度
    double oscillationFreq_ = 0.0;      // 摆动频率 -> 摆动和频率
    
    // 减速事件计数
    int earlyDeceleration_ = 0;         // 早期减速次数  -> 早减
    int lateDeceleration_ = 0;           // 晚期减速次数 -> 晚减
    int variableDeceleration_ = 0;       // 变异减速次数 ->  变异减速
    int prolongedDeceleration_ = 0;      // 延长减速次数
    int unclassifiedDeceleration_ = 0;   // 未分类减速次数
    
    // 胎动相关指标
    double fetalMovementFreq_ = 0.0;    // 胎动频率
    double fetalMovementAccelerationScore_ = 0.0; // 胎动后加速评分
    
    // 加速相关指标
    int accelerationType_ = 0;          // 加速类型
    double maxAccelerationDuration_ = 0.0; // 最长加速持续时间
    double maxAccelerationMagnitude_ = 0.0; // 最大加速幅度
    double accelerationFreq_ = 0.0;      // 加速频率 -> 加速
    
    // 总分
    int totalScore_ = 0;                 // 总分
    int motherHRTAccDel_ = 0 ;
    int fetalHRTAccDel_ = 0 ;
    

    // --》 减速是根据 早减， 晚减， 变异减速判断的
} ;
}

#endif
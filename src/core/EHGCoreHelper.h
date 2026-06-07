#ifndef EHGCOREHELPER_H
#define EHGCOREHELPER_H

#include <Eigen/Dense>
#include "core/config/EHGCoreConfig.h"
#include "EHGFeature.h"
#include "model/TrainedParametersModel.h"
#include "qrs_waveform.h"
#include "core/hr/offline_sliding/qrs/SourceDeduplicator.h"
#include <mutex>
#include <vector>
#include <string>
#include <fstream>
#include "core/etoco/ActivationImager.h"
#include "core/etoco/UcDetector.h"
#include "core/hr/offline_sliding/OfflineSlidingProcessor.h"
#pragma once

namespace FlexMatrix::Earth::Core{

class EHGCoreHelper
{
public:
    
    ~EHGCoreHelper() = default;

    static EHGCoreHelper &GetInstance() ;

    void SetMotherHRTSafeRange(const float &lower,const float &upper) {
        M_max = upper ;
        M_min = lower ;
    } 
    void SetFetalHRTSafeRange(const float &lower,const float &upper) {
        f_max = upper ;
        f_min = lower ;
    } 

    int Training(const Eigen::MatrixXd &signals, int fs)  ;

    /// 增量模式: 初始化 + 处理第一个窗口 (流式, 无需预知总长度)
    int InitAndProcessFirstWindow(const Eigen::MatrixXd& first_window, int fs);

    /// 增量模式: 逐窗推理（每4窗自动运行 Part B 并填充 feature）
    int Inference(const Eigen::MatrixXd& ecg_win, EHGFeature& feature);

    /// 增量模式: 最终输出
    int Finalize(EHGFeature& feature);
    // int Inference(const Eigen::MatrixXf &signals,EHGFeature &feature) ;
    // void Montage(EHGFeature &feature,float &mhr,float &fhr);
    // void rebuild(std::vector<float> &sp_m,std::vector<float> &sp_f,int Length,int EXLen_m,int EXLen_f,int &Next_EXlen_m,int &Next_EXlen_f);
    int Warn(const float &M_max,const float &M_min,const float &f_max,const float &f_min,int &stop_time,Eigen::MatrixXd& contraction_events,std::vector<WaringFeature> &warning_flags);
    int score(std::vector<double> &index_vetor1,int mod,const Eigen::MatrixXd& fmove_events,Eigen::MatrixXd& contraction_events);
	void reset_for_next_test();
    int GetETOCO(const Eigen::MatrixXf &signals,EHGFeature &feature)  ;
    void Precompute();

    /**
     * @brief 将 offline-sliding 结果填充到 EHGFeature 中
     *        替代原有 Montage + rebuild 的输出路径
     */
    void PopulateFeatureFromOfflineResult(EHGFeature &feature, int fs);
    // const Eigen::MatrixXf &GetSpatialKernel() const { return spatial_kernel_; }

    int DetectFetalMovementDetect(const std::vector<double> &ax,const std::vector<double> &ay,const std::vector<double> &az,
                                 const std::vector<double> &gx,const std::vector<double> &gy,const std::vector<double> &gz);

    using DeduplicateResult = OfflineSliding::DeduplicateResult;
    DeduplicateResult DeduplicateSources(const Eigen::MatrixXd& sources,
                                         double corr_th,
                                         int fs);
    
    EHGCoreHelper();
    bool SetRuntimeFolder(const std::string &runtimeFolder) ;

    // 新增：获取离线处理结果
    const OfflineSliding::OfflineSlidingResult& GetOfflineResult() const { return offline_result_; }
private:
   
    EHGCoreConfig &config_ = EHGCoreConfig::GetInstance() ;

    TrainedParametersModel trainedParameters_ ;
    int offline_num_ = 0;
    int online_num_ = 0;
    int online_wrong_num_ = 0;
    int new_size_m = 0,new_size_f = 0;
    int offline_on = 0 ;
    float mhr1 = 0,fhr1 = 0;
    int EXLen_m_ = 0,EXLen_f_ = 0;
    int Next_EXlen_m_ = 0,Next_EXlen_f_ = 0;
    float M_max = 120,M_min = 50,f_max = 160,f_min = 110;
    std::vector<double> sp_m,sp_f;
    // Eigen::MatrixXf accumulated_sp_m_;  // 母亲信号累积结果
    // Eigen::MatrixXf accumulated_sp_f_; 
#if 0
    std::vector<float> accumulated_sp_m_;  // 初始为空向量
    std::vector<float> accumulated_sp_f_;  // 初始为空向量
#endif
    Eigen::MatrixXf st_qrsf,st_qrsM;
    Eigen::MatrixXi qrsM_all,qrsf_all,qrsM,qrsf;
    Eigen::MatrixXf ar_m,ar_f;
    WaveformConfig config = {
        .single_peak_threshold = 0.85,
        .amplitude_threshold = 0.4,
        .correlation_threshold = 0.75,
        .peak_window_ms = 40,
        .sampling_rate = 200,
        .min_double_peak_interval = 20,
        .max_double_peak_interval = 60,
        .double_peak_similarity = 0.95
    };
    Eigen::MatrixXd contraction_events;
    // std::vector<WaringFeature> warning_flags;
    int warn_i = 0;

    // Eigen::MatrixXf spatial_kernel_;
    // ActivationImager activation_imager_;
    // UcDetector ucDetector_;

    // 新增成员
    OfflineSliding::OfflineSlidingProcessor processor_;
    OfflineSliding::OfflineSlidingResult offline_result_;
    int inference_count_ = 0;    ///< 已完成的 Inference 窗口计数
    int incremental_fs_ = 0;    ///< 增量模式下的采样率缓存
};

}

#endif
#include "core/EHGCoreHelper.h"
#include "EHGCore.h"
#include "EHGFeature.h"
#include "common/logger.h"
#include "offline.h"
#include "utils/FilterUtils.h"
#include <memory>

#ifdef __linux__
#include <unistd.h>
#endif
#include "core/config/EHGCoreConfig.h"
#include "online.h"
#include "PostProcessing.h"
#include "qrs_waveform.h"
#include "warning.h"
#include "core/etoco/ElectrodeCoords.h"
//#include "spatial_amplitude_consist.h"
//#include "PCA.h"
#include "core/etoco/PcaFusionOptimized.h"
#include <fstream>
#include <iomanip>
#include <vector>
#include <string>
#include <algorithm>
#include <cmath>
#include "preprocessUC.h"
#include "core/etoco/EtocoCore.h"
#include <unistd.h>
#include <limits.h>
#include "MotionDetector.h"
#include "Downsample.h"
#include <deque>
#include <numeric>




namespace FlexMatrix::Earth::Core{

// namespace {

// float trimmed_mean_16(const Eigen::RowVectorXf &row, int trim_each_side) {
//     const int n = static_cast<int>(row.size());
//     if (n <= 0) return 0.f;
//     if (trim_each_side < 0) trim_each_side = 0;
//     if (2 * trim_each_side >= n) trim_each_side = 0;

//     std::vector<float> v(static_cast<size_t>(n));
//     for (int i = 0; i < n; ++i) v[static_cast<size_t>(i)] = row(i);
//     std::sort(v.begin(), v.end());
//     const int start = trim_each_side;
//     const int end = n - trim_each_side;
//     float sum = 0.f;
//     int cnt = 0;
//     for (int i = start; i < end; ++i) {
//         sum += v[static_cast<size_t>(i)];
//         ++cnt;
//     }
//     return (cnt > 0) ? (sum / cnt) : 0.f;
// }

// static float median_inplace(std::vector<float> &x) {
//     if (x.empty()) return 0.f;
//     const size_t mid = x.size() / 2;
//     std::nth_element(x.begin(), x.begin() + static_cast<long>(mid), x.end());
//     return x[mid];
// }

// // Hampel filter: detect spikes using MAD in a sliding window and replace with median.
// static void hampel_filter_inplace(std::vector<float> &x, int window_size, float n_sigma = 3.0f) {
//     const int n = static_cast<int>(x.size());
//     if (n <= 0) return;
//     if (window_size < 3) return;
//     if (window_size % 2 == 0) window_size += 1;
//     const int half = window_size / 2;
//     const float k = 1.4826f;  // scale MAD to std for normal distribution

//     std::vector<float> out = x;
//     std::vector<float> win;
//     std::vector<float> dev;
//     win.reserve(static_cast<size_t>(window_size));
//     dev.reserve(static_cast<size_t>(window_size));

//     for (int i = 0; i < n; ++i) {
//         const int left = std::max(0, i - half);
//         const int right = std::min(n - 1, i + half);
//         win.clear();
//         for (int j = left; j <= right; ++j) win.push_back(x[static_cast<size_t>(j)]);
//         const float med = median_inplace(win);

//         dev.clear();
//         dev.reserve(win.size());
//         for (float v : win) dev.push_back(std::fabs(v - med));
//         const float mad = median_inplace(dev);
//         const float thresh = n_sigma * k * std::max(mad, 1e-12f);

//         if (std::fabs(x[static_cast<size_t>(i)] - med) > thresh) {
//             out[static_cast<size_t>(i)] = med;
//         }
//     }

//     x.swap(out);
// }
// // 替代 MATLAB griddata 的轻量级二维插值算法：反距离权重 (IDW)
// static void generate_activation_image_idw(const std::vector<float>& x_coords, 
//     const std::vector<float>& y_coords, 
//     const Eigen::VectorXf& feat_norm, 
//     int resolution, 
//     std::vector<float>& image_grid) {
// image_grid.assign(resolution * resolution, 0.0f);
// if (x_coords.empty() || feat_norm.size() != x_coords.size()) return;

// // 获取坐标范围 (增加 1cm 边距，与 MATLAB xq, yq 对应)
// float min_x = *std::min_element(x_coords.begin(), x_coords.end()) - 1.0f;
// float max_x = *std::max_element(x_coords.begin(), x_coords.end()) + 1.0f;
// float min_y = *std::min_element(y_coords.begin(), y_coords.end()) - 1.0f;
// float max_y = *std::max_element(y_coords.begin(), y_coords.end()) + 1.0f;

// float dx = (max_x - min_x) / (resolution - 1);
// float dy = (max_y - min_y) / (resolution - 1);

// for (int row = 0; row < resolution; ++row) {
// float py = min_y + row * dy;
// for (int col = 0; col < resolution; ++col) {
// float px = min_x + col * dx;

// float num = 0.0f;
// float den = 0.0f;
// bool exact_match = false;

// for (size_t i = 0; i < x_coords.size(); ++i) {
// float d2 = (px - x_coords[i]) * (px - x_coords[i]) + (py - y_coords[i]) * (py - y_coords[i]);
// if (d2 < 1e-5f) { // 点重合
// image_grid[row * resolution + col] = feat_norm(i) * 100.0f;
// exact_match = true;
// break;
// }
// float w = 1.0f / (d2 * d2); // 权重 = 1 / d^4，让热力点更聚拢
// num += w * feat_norm(i);
// den += w;
// }

// if (!exact_match && den > 0.0f) {
// image_grid[row * resolution + col] = (num / den) * 100.0f; // 映射到 0~100
// }
// }
// }
// }

// } // namespace
// // 放在源文件顶部命名空间中
// static float calculate_mad(const std::vector<float>& data, float baseline) {
//     if (data.empty()) return 1.0f;
//     std::vector<float> devs(data.size());
//     for (size_t i = 0; i < data.size(); ++i) {
//         devs[i] = std::fabs(data[i] - baseline);
//     }
//     return 1.4826f * median_inplace(devs);
// }

// static float median_copy(const std::vector<float>& data) {
//     if (data.empty()) return 0.0f;
//     std::vector<float> tmp = data;
//     return median_inplace(tmp);
// }

EHGCoreHelper::EHGCoreHelper()
{
    // isTrainingSuccess_ = false ;
}

EHGCoreHelper &EHGCoreHelper::GetInstance()
{
    static EHGCoreHelper instance;
    return instance;
}

void EHGCoreHelper::Precompute()
{
    const int n_channels = EHGCoreConfig::GetInstance().GetChannelNumber();
    if (n_channels <= 0) {
        spatial_kernel_.resize(0, 0);
        return;
    }

    // 获取所有电极中心坐标（单位：cm）
    std::vector<float> x_cm(static_cast<size_t>(n_channels));
    std::vector<float> y_cm(static_cast<size_t>(n_channels));
    if (n_channels == ElectrodeConfig::TotalCount) {
        GetAllElectrodeCenters(x_cm.data(), y_cm.data());
    } else {
        // 通道数不是 16 时退化为单位阵（不做空间平滑）
        spatial_kernel_ = Eigen::MatrixXf::Identity(n_channels, n_channels);
        return;
    }

    // 高斯核参数：sigma = 2.5 cm（电极间距）
    const float sigma = 2.0f;
    const float sigma2 = sigma * sigma;
    const float two_sigma2 = 2.f * sigma2;

    spatial_kernel_.resize(n_channels, n_channels);
    for (int i = 0; i < n_channels; ++i) {
        float sum = 0.f;
        for (int j = 0; j < n_channels; ++j) {
            const float dx = x_cm[static_cast<size_t>(i)] - x_cm[static_cast<size_t>(j)];
            const float dy = y_cm[static_cast<size_t>(i)] - y_cm[static_cast<size_t>(j)];
            const float dist2 = dx * dx + dy * dy;
            const float w = std::exp(-dist2 / two_sigma2);
            spatial_kernel_(i, j) = w;
            sum += w;
        }
        // 行归一化
        if (sum > 0.f) {
            spatial_kernel_.row(i) /= sum;
        } else {
            spatial_kernel_.row(i).setConstant(1.f / static_cast<float>(n_channels));
        }
    }
}

#if 0
void EHGCoreHelper::file_output(const std::string &savepath, 
    const std::vector<float> &vec, 
    const std::string &delimiter) {
    std::ofstream ofs(savepath);
    if (!ofs.is_open()) {  // 注意：原代码 if (ofs.is_open()) 逻辑反了！应判断“是否打开失败�?
    SPDLOG_DEBUG("无法打开输出文件：{}", savepath);
    return;
    }
// 版本2：每行一个元素（取消注释后使用）
for (size_t i = 0; i < vec.size(); ++i) {
    ofs << vec[i] << "\n";
}

ofs.close();
}

// 新增重载函数：处�? Eigen::MatrixXi
void EHGCoreHelper::file_output1(const std::string &savepath, 
                const Eigen::MatrixXi &mat, 
                const std::string &delimiter) {
    std::ofstream ofs(savepath);
    if (!ofs.is_open()) {  
        SPDLOG_DEBUG("无法打开输出文件：{}", savepath);
        return;
    }

    // 遍历矩阵的每一�?
    for (int row = 0; row < mat.rows(); ++row) {
        // 遍历当前行的每一�?
        for (int col = 0; col < mat.cols(); ++col) {
            ofs << mat(row, col);  // 写入矩阵元素
            // 列分隔符：最后一个元素除�?
            if (col != mat.cols() - 1) {
                ofs << delimiter;
            }
        }
        ofs << "\n";  // 行结束，换行
    }

    ofs.close();
}

#endif

int EHGCoreHelper::Training(const Eigen::MatrixXf &signals) 
{
    auto &config = EHGCoreConfig::GetInstance() ;
    
    MatrixXf wm,wf,Qm(CHANNELS*(2*R_DELAY+1),CHANNELS*(2*R_DELAY+1)),Qf(CHANNELS*(2*R_DELAY+1),CHANNELS*(2*R_DELAY+1));
    int offline_on ;
    float larger = 0;
    double offtime = 0;
    int num_m=0,num_f=0;
    int fs = config.GetSamlingFrequency() ;
    int R = config.GetRDelay() ;
    // offline(fs,R, signals, &Qm,  &wm,  &Qf,  &wf,  &offline_on,  &larger,  &offtime,  &num_m,  &num_f) ;
    int offline_err = 0;
    offline(
        fs, 
        R_DELAY, 
        signals, 
        Qm, wm, Qf, wf,
        offline_err,
        larger,
        offtime,
        num_m,num_f
    );
    offline_num_ ++;
    trainedParameters_.SetQm(Qm) ;
    trainedParameters_.SetWm(wm) ;
    trainedParameters_.SetQf(Qf) ;
    trainedParameters_.SetWf(wf) ;
    trainedParameters_.SetNumF(num_f) ;
    trainedParameters_.SetNumM(num_m) ;
    if(offline_err||(Qm.array().isNaN().any())||(wm.array().isNaN().any())||(Qf.array().isNaN().any())||(wf.array().isNaN().any())||(!Qm.any())||(!Qf.any())||(!wm.any())||(!wf.any())){
        return -1 ;
    }
    return 0 ;
}

int EHGCoreHelper::Inference(const Eigen::MatrixXf &signals,EHGFeature &feature)
{
    int fs = EHGCoreConfig::GetInstance().GetSamlingFrequency() ;
    int mhr ;
    int fhr ;
    Eigen::MatrixXf Semf ;
    Eigen::MatrixXi RRm ;
    Eigen::MatrixXi RRf ;
    Eigen::MatrixXf Sem ;
    Eigen::MatrixXf Sef ;
    Eigen::MatrixXf Qm = trainedParameters_.GetQm() ;
    Eigen::MatrixXf wm  = trainedParameters_.GetWm() ;
    Eigen::MatrixXf Qf = trainedParameters_.GetQf() ;
    Eigen::MatrixXf Wf  = trainedParameters_.GetWf() ;
    std::vector<float> sp_m;  // 母亲信号片段（时间序列）
    std::vector<float> sp_f;
    float larger = 0;
    double ontime = 0;
    int Length = 0;
    int last_offline_on = offline_on ;
    int num_m = trainedParameters_.GetNumM() ;
    int num_f = trainedParameters_.GetNumF() ;
    online(fs, R_DELAY, signals, Qm, wm, Qf, Wf, Semf, Sem, Sef, qrsM, qrsf,offline_on,mhr,fhr,larger,ontime,num_m,num_f,RRm,RRf,ar_m,ar_f);
    online_num_ ++;
    if(last_offline_on != offline_on)
    {
        online_wrong_num_ ++;
    }else{
        Montage(feature,mhr1,fhr1);
#if 0
        std::string qrsM_all_path = "/home/gxh/workspace/EHGCore/data/qrsM_all.txt";
        EHGCoreHelper::file_output1(qrsM_all_path, qrsM_all, "\n");
        std::string qrsf_all_path = "/home/gxh/workspace/EHGCore/data/qrsf_all.txt";
        EHGCoreHelper::file_output1(qrsf_all_path, qrsf_all, "\n");
#endif
        feature.SetMotherHeartRate(mhr1);
        feature.SetFetalHeartRate(fhr1);
        Length = WINDOW_STEP * (online_wrong_num_ + 1);
        rebuild(sp_m,sp_f,Length,EXLen_m_,EXLen_f_,Next_EXlen_m_,Next_EXlen_f_);
        if(!sp_m.empty()){
            feature.SetMECG(sp_m);
        }
        if(!sp_f.empty()){
            feature.SetFECG(sp_f);
        }
#if 0
        if (accumulated_sp_m_.empty()) {
            accumulated_sp_m_ = sp_m;  // 首次拼接：直接赋值（等价�? "�?" 状态）
        } else { 
            accumulated_sp_m_.insert(
                accumulated_sp_m_.end(), 
                sp_m.begin(), 
                sp_m.end()
            );
        }                 
        if (accumulated_sp_f_.empty()) {
            accumulated_sp_f_ = sp_f;
        } else { 
            accumulated_sp_f_.insert(
                accumulated_sp_f_.end(), 
                sp_f.begin(), 
                sp_f.end()
            );
        }
#endif
        EXLen_m_ = Next_EXlen_m_;
        EXLen_f_ = Next_EXlen_f_;
        online_wrong_num_ = 0;      
#if 0
        // 保存母亲累积信号
        std::string sp_m_path = "/home/gxh/workspace/EHGCore/data/accumulated_sp_m.txt";
        file_output(sp_m_path, accumulated_sp_m_);  // 默认用空格分�?

        // 保存胎儿累积信号（每行一个元素）
        std::string sp_f_path = "/home/gxh/workspace/EHGCore/data/accumulated_sp_f.txt";
        file_output(sp_f_path, accumulated_sp_f_, "\n");  // 自定义分隔符为换�?
#endif
        if(qrsf_all.size() == 0 || qrsM_all.size() == 0){
        }else{
            warn_i++;
            if(warn_i > 10){
                warn_i = 0;
                std::vector<WaringFeature> warning_flags;
                int stop_time = 20000;
                Warn(M_max,M_min,f_max,f_min,stop_time,contraction_events,warning_flags);
                feature.SetWaning(warning_flags) ;
            }
        }
    }

    return offline_on ;
}

void EHGCoreHelper::Montage(EHGFeature &feature,float &mhr,float &fhr)
{
    int last_len = (offline_num_+online_num_-2)*config_.GetOnlineStep();
    mhr = 0,fhr = 0;
    int  data_step = WINDOW_STEP * (online_wrong_num_ + 1);
    if(new_size_m == 0){
        new_size_m = filterAndAppendQRS1(qrsM, qrsM_all, last_len, int(ECG_OUT / WINDOW_STEP),ECG_OUT + WINDOW_STEP + WINDOW_EX, new_size_m, 1);
    }else{
        new_size_m = filterAndAppendQRS1(qrsM, qrsM_all, last_len, online_wrong_num_,data_step + WINDOW_EX, new_size_m, 1);
    }
    if (new_size_f == 0) {
        new_size_f = filterAndAppendQRS1(qrsf, qrsf_all, last_len, int(ECG_OUT / WINDOW_STEP),ECG_OUT + WINDOW_STEP + WINDOW_EX, new_size_f, 0);
        new_size_f = filterAndAppendQRS1(qrsf, qrsf_all, last_len, int(ECG_OUT / WINDOW_STEP) - 1,ECG_OUT + WINDOW_STEP + WINDOW_EX, new_size_f, 0);
        new_size_f = filterAndAppendQRS1(qrsf, qrsf_all, last_len, int(ECG_OUT / WINDOW_STEP) - 2,ECG_OUT + WINDOW_STEP + WINDOW_EX, new_size_f, 0);
        complementRecentRRIntervals(qrsf_all, new_size_f, FETAL_IDEAL_INTERVAL,FETAL_MIN_INTERVAL, 0);
    } else{
        new_size_f = filterAndAppendQRS1(qrsf, qrsf_all, last_len, online_wrong_num_,data_step + WINDOW_EX, new_size_f, 0);
        new_size_f = filterAndAppendQRS1(qrsf, qrsf_all, last_len, online_wrong_num_ - 1,data_step + WINDOW_EX, new_size_f, 0);
        new_size_f = filterAndAppendQRS1(qrsf, qrsf_all, last_len, online_wrong_num_ - 2,data_step + WINDOW_EX, new_size_f, 0);
        complementRecentRRIntervals(qrsf_all, new_size_f + 2,FETAL_IDEAL_INTERVAL, FETAL_MIN_INTERVAL,0);
    }
    online_wrong_num_ = 0;
    if(qrsf_all.size() >= 15){
        ArrayXi last_13(13);
        int si = qrsf_all.size();
        for (int i=0;i<13;i++)
        {
            last_13(i) = qrsf_all(si-15+i,0);
        }
        ArrayXi deltas(12);
        for (int i = 0; i < 12; ++i) {
            deltas[i] = last_13[i + 1] - last_13[i];
        }
        int min_idx, max_idx;
        deltas.minCoeff(&min_idx);
        deltas.maxCoeff(&max_idx);
        VectorXi delta_vec = deltas.matrix().cast<int>();
        int idx_small = std::min(min_idx, max_idx);
        int idx_large = std::max(min_idx, max_idx);
        if (idx_small == idx_large){
            idx_small = (idx_small + 1) % 12;
        }
        Eigen::VectorXi new_delta_vec(delta_vec.size() - 2);
        int new_idx = 0;
        for (int i = 0; i < delta_vec.size(); ++i) {
            if (i != idx_large && i != idx_small) {
                new_delta_vec(new_idx++) = delta_vec(i);
            }
        }
        delta_vec = new_delta_vec;
        fhr = 200.0/(delta_vec.sum() / 10.0)*60.0;
    }
    if(qrsM_all.size() >= 15){
        ArrayXi last_13(13);
        int si = qrsM_all.size();
        for (int i=0;i<13;i++)
        {
            last_13(i) = qrsM_all(si-15+i,0);
        }
        ArrayXi deltas(12);
        for (int i = 0; i < 12; ++i) {
            deltas[i] = last_13[i + 1] - last_13[i];
        }
        int min_idx, max_idx;
        deltas.minCoeff(&min_idx);
        deltas.maxCoeff(&max_idx);
        VectorXi delta_vec = deltas.matrix().cast<int>();
        int idx_small = std::min(min_idx, max_idx);
        int idx_large = std::max(min_idx, max_idx);
        if (idx_small == idx_large){
            idx_small = (idx_small + 1) % 12;
        }
        Eigen::VectorXi new_delta_vec(delta_vec.size() - 2);
        int new_idx = 0;
        for (int i = 0; i < delta_vec.size(); ++i) {
            if (i != idx_large && i != idx_small) {
                new_delta_vec(new_idx++) = delta_vec(i);
            }
        }
        delta_vec = new_delta_vec;
        mhr = 200.0/(delta_vec.sum() / 10.0)*60.0;
    }
    //LOGGER_DEBUG("mhr:{}", mhr);
    //LOGGER_DEBUG("fhr:{}", fhr);
    // printf("mhr:%f\n",mhr);
    // printf("fhr:%f\n",fhr);
   
    //LOGGER_DEBUG("qrsM_all:{}", qrsM_all);
    //std::cout << "qrsM_all:\n" << qrsM_all << std::endl;
    //std::cout << "qrsf_all:\n" << qrsf_all << std::endl;
    // std::cout << "last_len:" << last_len << std::endl;
    qrsM.resize(0, 0);
    qrsf.resize(0, 0);
}

void EHGCoreHelper::rebuild(std::vector<float> &sp_m,std::vector<float> &sp_f,int Length,int EXLen_m,int EXLen_f,int &Next_EXlen_m,int &Next_EXlen_f)
{
    MatrixXf st_qrsf1 = buildStandardTemplate(ar_f, FS, 40.0f);
    MatrixXf st_qrsM1 = buildStandardTemplate(ar_m, FS, 40.0f);
    int kk = 0;
    int should_save1 = should_save_new_waveform(
        st_qrsf,
        st_qrsf1,
        config
    );
    int should_save2 = should_save_new_waveform(
        st_qrsM,
        st_qrsM1,
        config
    );
    if(should_save1){
        st_qrsf = st_qrsf1;
    }
    if(should_save2){
        st_qrsM = st_qrsM1;
    }
    LOGGER_DEBUG("st_qrsM.size():{}", st_qrsM.size());
    LOGGER_DEBUG("st_qrsf.size():{}", st_qrsf.size());
    MatrixXf last_x_rows_m,x_rows_m,last_x_rows_f,x_rows_f;
    MatrixXf sp_m_ = MatrixXf::Zero(Length, 1);
    MatrixXf sp_f_ = MatrixXf::Zero(Length, 1);
    int last_len = (offline_num_+online_num_-3)*config_.GetOnlineStep();
    int data_step = WINDOW_STEP * (online_wrong_num_ + 1);
    int low_ = last_len + ECG_OUT;
    int high_ = low_ + data_step;
    if(EXLen_m != 0){
        last_x_rows_m = st_qrsM.bottomRows(EXLen_m);
        sp_m_.middleRows(0,EXLen_m) = last_x_rows_m;
    }
    if(EXLen_f != 0){
        last_x_rows_f = st_qrsM.bottomRows(EXLen_f);
        sp_f_.middleRows(0,EXLen_f) = last_x_rows_f;
    }
    if(qrsM_all.size()<12){ 
        // LOGGER_DEBUG("qrsM_all.size():{}", qrsM_all.size());
        // LOGGER_DEBUG("st_qrsM:\n{}", st_qrsM);
        for(int i=0;i<qrsM_all.size();i++){
            if(i != 0 ){
                if(((qrsM_all(i,0)-qrsM_all(i-1,0))<MOTHER_MIN_INTERVAL) && kk == 1){
                    kk = 0;
                    continue;
                }
            }
            kk = 0;
            if((EXLen_m != 0) && (qrsM_all(i,0)-low_)<20){
                continue;
            }
            if(qrsM_all(i,0) >= low_ && qrsM_all(i,0) < high_){
                kk = 1;
                int lo = qrsM_all(i,0) - low_; 
                if((high_-qrsM_all(i,0))<40){
                    Next_EXlen_m = qrsM_all(i,0)+40-high_;
                    int ll = high_-qrsM_all(i,0);
                    x_rows_m = st_qrsM.middleRows(0,ll);
                    sp_m_.middleRows(lo,ll) = x_rows_m;
                }else{
                    sp_m_.middleRows(lo,40) = st_qrsM;
                }
            }
        }
    }
    else{
        int sz = qrsM_all.size();
        for(int i=0;i<12;i++){
            if((sz-i-1) != 0){
                if(((qrsM_all(sz-1-i,0)-qrsM_all(sz-2-i,0))<MOTHER_MIN_INTERVAL) && kk){
                    kk = 0;
                    continue;
                }
            }
            kk = 0;
            if((EXLen_m != 0) && (qrsM_all(sz-1-i,0)-low_)<20){
                continue;
            }
            if(qrsM_all(sz-1-i,0) >= low_ && qrsM_all(sz-1-i,0) < high_){
                kk = 1;
                int lo = qrsM_all(sz-1-i,0) - low_; 
                if((high_-qrsM_all(sz-1-i,0))<40){
                    Next_EXlen_m = qrsM_all(sz-1-i,0)+40-high_;
                    int ll = high_-qrsM_all(sz-1-i,0);
                    x_rows_m = st_qrsM.middleRows(0,ll);
                    sp_m_.middleRows(lo,ll) = x_rows_m;
                }else{
                    sp_m_.middleRows(lo,40) = st_qrsM;
                }
            }
        }
    }

    if(qrsf_all.size()<12)
    {
        for(int i=0;i<qrsf_all.size();i++){
            if(i != 0 ){
                if(((qrsf_all(i,0)-qrsf_all(i-1,0))<FETAL_MIN_INTERVAL) && kk == 1){
                    kk = 0;
                    continue;
                }
            }
            kk = 0;
            if((EXLen_f != 0) && (qrsf_all(i,0)-low_)<20){
                continue;
            }
            if(qrsf_all(i,0) >= low_ && qrsf_all(i,0) < high_){
                kk = 1;
                int lo = qrsf_all(i,0) - low_; 
                if((high_-qrsf_all(i,0))<40){
                    Next_EXlen_f = qrsf_all(i,0)+40-high_;
                    int ll = high_-qrsf_all(i,0);
                    x_rows_f = st_qrsM.middleRows(0,ll);
                    sp_f_.middleRows(lo,ll) = x_rows_f;
                }else{
                    sp_f_.middleRows(lo,40) = st_qrsM;
                }
            }
        }
    }else{
        int sz = qrsf_all.size();
        for(int i=0;i<12;i++){
            if((sz-i-1) != 0){
                if(((qrsf_all(sz-1-i,0)-qrsf_all(sz-2-i,0))<FETAL_MIN_INTERVAL) && kk == 1){
                    kk = 0;
                    continue;
                }
            }
            kk = 0;
            if((EXLen_f != 0) && (qrsf_all(sz-i-1,0)-low_)<20){
                continue;
            }
            if(qrsf_all(sz-1-i,0) >= low_ && qrsf_all(sz-1-i,0) < high_){
                kk = 1;
                int lo = qrsf_all(sz-1-i,0) - low_; 
                if((high_-qrsf_all(sz-1-i,0))<40){
                    Next_EXlen_f = qrsf_all(sz-1-i,0)+40-high_;
                    int ll = high_-qrsf_all(sz-1-i,0);
                    x_rows_f = st_qrsM.middleRows(0,ll);
                    sp_f_.middleRows(lo,ll) = x_rows_f;
                }else{
                    sp_f_.middleRows(lo,40) = st_qrsM;
                }
            }
        }
    }
    sp_m.assign(sp_m_.data(), sp_m_.data() + sp_m_.size());
    sp_f.assign(sp_f_.data(), sp_f_.data() + sp_f_.size());
    if(Next_EXlen_m > 40){
        Next_EXlen_m = 0;
    }
    if(Next_EXlen_f > 40){
        Next_EXlen_f = 0;
    }
}

int EHGCoreHelper::Warn(const float &M_max,const float &M_min,const float &f_max,const float &f_min,int &stop_time,Eigen::MatrixXd& contraction_events,std::vector<WaringFeature> &warning_flags)
{
    warning_flags = warning_all_vector(FS, qrsf_all,qrsM_all,contraction_events,M_max, M_min, f_max, f_min);
    int last_len = (offline_num_+online_num_)*config_.GetOnlineStep();
    int Warn_max = 0;
    int si = qrsf_all.size();
    if (si != 0){
        int last_ar = qrsf_all((si-1),0);
        if((last_len - last_ar) > stop_time){
            Warn_max = 1;
        }
    }
    for(auto &waring : warning_flags){
        if(WarningType::MOTHER_HRT == waring.GetWaringType()){
            if(mhr1 > M_max){
                waring.SetWarningParameter(std::make_shared<WarningMotherHRTParameter>(false)) ;
            }else if(mhr1 < M_min)
            {
                waring.SetWarningParameter(std::make_shared<WarningMotherHRTParameter>(true)) ;
            }else{
                waring.SetIsWarning(false) ;
            }
        }

        if(WarningType::FETAL_HRT == waring.GetWaringType()){
            if(fhr1 > f_max){
                waring.SetWarningParameter(std::make_shared<WarningFetalHRTParameter>(false)) ;
            }else if(fhr1 < f_min)
            {
                waring.SetWarningParameter(std::make_shared<WarningFetalHRTParameter>(true)) ;
            }else{
                waring.SetIsWarning(false) ;
            }
        }
    }
    // if(mhr1 > M_max || mhr1 < M_min){
    //     warning_flags[1] = 1;
    // }else{
    //     warning_flags[1] = 0;
    // }
    // if(fhr1 > f_max || fhr1 < f_min){
    //     warning_flags[0] = 1;
    // }else{
    //     warning_flags[0] = 0;
    // }
    return Warn_max;
}

/**
 @param [out] index_vetor1 参考具体实�?
 @param [in] mod 评分方法  0:是fischer,1:Krebs ,2: 是NST,3: CST
 @param [in] fmove_events 胎动，一列的矩阵，为胎动时间，输入最好是胎动结束时间 2*n
 @param [in] contraction_events 宫缩信息，两列的矩阵，第一列为宫缩开始时间，第二列为宫缩持续时间，每一行对应一个宫缩事件
 */
int EHGCoreHelper::score(std::vector<double> &index_vetor1,int mod,const Eigen::MatrixXd& fmove_events,Eigen::MatrixXd& contraction_events)
{
      std::vector<double>index_1 = index_vector(FS,qrsf_all,contraction_events,fmove_events);
      if(mod == 0){//Fischer
        index_vetor1[0] = index_1[0];//基线
        index_vetor1[1] = index_1[1];//摆动幅度
        index_vetor1[2] = index_1[12];//胎动后加速评�?
        index_vetor1[3] = index_1[8];//胎动频率
        //以下为减�?
        for(int i=0;i<5;i++){
            index_vetor1[4+i] = index_1[3+i];
        }
      }
    if(mod == 1){//Krebs
        index_vetor1[0] = index_1[0];//基线
        index_vetor1[1] = index_1[1];//摆动幅度
        index_vetor1[2] = index_1[9];//加速类�?
        //以下为减�?
        for(int i=0;i<5;i++){
        index_vetor1[3+i] = index_1[3+i];
        }
    }
    if(mod == 2){//NST
        index_vetor1[0] = index_1[0];//基线
        index_vetor1[1] = index_1[1];//摆动幅度
        index_vetor1[2] = index_1[10];//加速时�?
        index_vetor1[3] = index_1[11];//加速幅�?
        index_vetor1[4] = index_1[8];//胎动频率
    }
    if(mod == 3){//CST
        index_vetor1[0] = index_1[0];//基线
        index_vetor1[1] = index_1[1];//摆动幅度
        index_vetor1[2] = index_1[2];//摆动频率
        index_vetor1[3] = index_1[13];//加速频�?,单位为每20分钟
        //以下为减�?
        for(int i=0;i<5;i++){
            index_vetor1[4+i] = index_1[3+i];
        }
    }
    return 0;
}

int EHGCoreHelper::GetETOCO(const Eigen::MatrixXf &signals,EHGFeature &feature)  
{
    MatrixXf ehgFiltFinal ;
    PreprocessUC(signals, EHGCoreConfig::GetInstance().GetSamlingFrequency(), ehgFiltFinal);
    MatrixXf RmsCurve ;
    // 16 通道各通道分别提取 eTOCO，RmsCurve 为 (n_samples, n_channels)
    ExtractEtoco(ehgFiltFinal, EHGCoreConfig::GetInstance().GetSamlingFrequency(), RmsCurve);
    // std::cout << RmsCurve(0, 0)<< std::endl;
    // std::cout << "Final PCA Out[last]: " << RmsCurve(0, 0) << std::endl;
    /*// 利用主循环外预计算的空间权重对多通道做一致性加权与空间处理
    {
        const Eigen::MatrixXf &kernel = GetSpatialKernel();
        if (kernel.rows() == RmsCurve.cols() && kernel.cols() == RmsCurve.cols()) {
            Eigen::MatrixXf etoco_weighted;
            spatial_amplitude_consist(RmsCurve, kernel, etoco_weighted);
            RmsCurve = std::move(etoco_weighted);
        }
    }*/
    // 声明三路输出变量（作用域覆盖到 PCA 调用）
    std::vector<double>              sac_amp_weight;   // [n_channels] 各通道权重
    std::vector<int>                 sac_active_idx;   // [K] 优质通道索引(0-based)
    std::vector<std::vector<double>> sac_etoco_weighted_vec; // [n_channels][n_samples]

    {
        const int n_ch  = static_cast<int>(RmsCurve.cols());
        const int n_smp = static_cast<int>(RmsCurve.rows());
        const Eigen::MatrixXf &kernel = GetSpatialKernel();

        // Step A: RmsCurve [n_smp, n_ch] → std::vector<vector<double>> [n_ch][n_smp]
        std::vector<std::vector<double>> etoco_in(
            static_cast<size_t>(n_ch),
            std::vector<double>(static_cast<size_t>(n_smp)));
        for (int ch = 0; ch < n_ch; ++ch)
            for (int t = 0; t < n_smp; ++t)
                etoco_in[static_cast<size_t>(ch)][static_cast<size_t>(t)] =
                    static_cast<double>(RmsCurve(t, ch));

        // Step B: kernel [n_ch, n_ch] → std::vector<vector<double>>
        std::vector<std::vector<double>> kernel_vec(
            static_cast<size_t>(n_ch),
            std::vector<double>(static_cast<size_t>(n_ch)));
        if (kernel.rows() == n_ch && kernel.cols() == n_ch) {
            for (int i = 0; i < n_ch; ++i)
                for (int j = 0; j < n_ch; ++j)
                    kernel_vec[static_cast<size_t>(i)][static_cast<size_t>(j)] =
                        static_cast<double>(kernel(i, j));
        } else {
            // 核维度不匹配时退化为单位阵（不做空间平滑）
            for (int i = 0; i < n_ch; ++i)
                kernel_vec[static_cast<size_t>(i)][static_cast<size_t>(i)] = 1.0;
        }

        // Step C: 调用 spatial_amplitude_consist_2，取全部三路输出
        const double fs_d = static_cast<double>(
            EHGCoreConfig::GetInstance().GetSamlingFrequency());
        SpatialAmpResult sac_result =
            SpatialAmplitudeConsist2(etoco_in, kernel_vec, fs_d);

        sac_amp_weight        = sac_result.amp_weight_out;  // [n_ch]
        sac_active_idx        = sac_result.active_ch_idx;   // [K]
        sac_etoco_weighted_vec = sac_result.etoco_weighted; // [n_ch][n_smp]

        // Step D: 将加权后结果写回 RmsCurve [n_smp, n_ch]
        for (int ch = 0; ch < n_ch; ++ch)
            for (int t = 0; t < n_smp; ++t)
                RmsCurve(t, ch) = static_cast<float>(
                    sac_etoco_weighted_vec[static_cast<size_t>(ch)]
                                         [static_cast<size_t>(t)]);

        // 兜底：若输出为空则填均等权重
        if (sac_amp_weight.empty()) {
            sac_amp_weight.assign(static_cast<size_t>(n_ch),
                                  1.0 / static_cast<double>(n_ch));
        }
        if (sac_active_idx.empty()) {
            sac_active_idx.resize(static_cast<size_t>(n_ch));
            std::iota(sac_active_idx.begin(), sac_active_idx.end(), 0);
        }
    }
#if 0
    //std::cout << "Final PCA Out[quanzhong]: " << RmsCurve(0, 0) << std::endl;
    {
        std::ofstream ofs_pre("/home/zlan/workspace/earth/EHGCore/data/pre_pca_16ch_1.txt", std::ios::app);
        if (ofs_pre) {
            // 我们只保存当前步长（最后 50 点）的中间值，避免重复保存窗口重叠部分
            int step = EHGCoreConfig::GetInstance().GetETOCOOnlineStep();
            int start = std::max(3000, 3000);
            for (int i = start; i < 3000+step; ++i) {
                for (int j = 0; j < RmsCurve.cols(); ++j) {
                    ofs_pre << RmsCurve(i, j) << (j == RmsCurve.cols() - 1 ? "" : ",");
                }
                ofs_pre << "\n";
            }
            //  std::cout << "Final PCA Out[last]: " << RmsCurve(0, 0) << std::endl;
        }
    }
#endif
    
    /*std::vector<float> fused_amp;
    if (RmsCurve.rows() > 0 && RmsCurve.cols() > 0) {
        // PCA 算法期望的输入维度是 [通道数, 采样点数]，即 [n_ch, n_samples]
        // 因此需要对 [n_samples, n_channels] 的 RmsCurve 进行转置
        Eigen::MatrixXf RmsCurve_T = RmsCurve.transpose();
        pca_fusion_strict(RmsCurve_T, fused_amp);
    }*/
     // 静态实例和计数器（跨帧持久化，对应 MATLAB persistent）
    static PcaFusionOptimized pca_processor;
    static int pca_update_counter  = 0;
    const  int update_interval     = 10;   // 对应 MATLAB update_interval = 10
    const  int max_counter_limit   = 1000; // 对应 MATLAB if counter>=1000, reset

    std::vector<float> fused_amp;

    if (RmsCurve.rows() > 0 && RmsCurve.cols() > 0 &&
        !sac_etoco_weighted_vec.empty()) {

        // 对应 MATLAB: pca_update_counter = pca_update_counter + 1;
        pca_update_counter++;

        // 对应 MATLAB: update_now = (mod(pca_update_counter, update_interval) == 1);
        bool should_update = (pca_update_counter % update_interval == 1);

        // 对应 MATLAB: if pca_update_counter >= 1000, pca_update_counter = 0; end
        if (pca_update_counter >= max_counter_limit) {
            pca_update_counter = 0;
        }

        // 调用 PCAFusionOptimized::process（对应 pca_fusion_200HZ）
        // 输入：sac_etoco_weighted_vec [n_ch][n_smp] (double vector，与接口匹配)
        //       should_update          bool
        //       sac_amp_weight         [n_ch] double vector
        //       sac_active_idx         [K]    int vector
        std::vector<double> fused_amp_d =
            pca_processor.ProcessData(sac_etoco_weighted_vec,
                                  should_update,
                                  sac_amp_weight,
                                  sac_active_idx);

        if (fused_amp_d.empty()) {
            LOGGER_DEBUG("PCA process 返回空向量，本帧跳过");
            feature.SetETOCOStrength(0.0f);
            return 0;
        }

        // double → float 转换
        fused_amp.resize(fused_amp_d.size());
        for (size_t i = 0; i < fused_amp_d.size(); ++i)
            fused_amp[i] = static_cast<float>(fused_amp_d[i]);
    }
    //std::cout << "Final PCA Out[pca]: " << fused_amp.back() << std::endl;
    // --- 【PCA 之后】：保存融合后的单通道数据 ---
#if 0
    {
        std::ofstream ofs_post("/home/zlan/workspace/earth/EHGCore/data/post_pca_fused_1.txt", std::ios::app);
        if (ofs_post) {
            int step = EHGCoreConfig::GetInstance().GetETOCOOnlineStep();
            int start = fused_amp.size() - step;
            for (size_t i = start; i < fused_amp.size(); ++i) {
                ofs_post << fused_amp[i] << "\n";
                // std::cout << "Final PCA Out[last]: " << fused_amp[i] << std::endl;
            }
            if (!fused_amp.empty()) {
            
        }
        }
    }
#endif
    
    /*const int step = EHGCoreConfig::GetInstance().GetETOCOOnlineStep();
    const int total_rows = fused_amp.size(); // 如果 PCA 函数失败，这里是 0
    const int start_row = total_rows - step; // 0 - 50 = -50
    const int actual_len = step;*/
    const int step       = EHGCoreConfig::GetInstance().GetETOCOOnlineStep();
    const int total_rows = static_cast<int>(fused_amp.size());
    // std::max(0, ...) 保护：fused_amp 不足 step 长时从头取，不会负数越界
    const int win_center = 3000;  // win_size/2
    const int start_row  = win_center; 
    const int actual_len = step ;// 实际可取长度，≤ step

    std::vector<float> etoco;
    etoco.reserve(static_cast<size_t>(std::max(0, step)));
    for (int i = win_center; i < win_center + step; i++) {
        etoco.push_back(fused_amp[static_cast<size_t>(i)]);
        // std::cout << "Final PCA Out[fus]: " << fused_amp[static_cast<size_t>(i)] << std::endl;
    }
    // std::cout << "Final PCA Out[last]: " << etoco.back() << std::endl;

    // ... 前面的 PCA 融合代码保持不变 ...
    if (!etoco.empty()) {
        // 填入你提供的系数 (使用 float 精度)
        static const std::vector<float> B_COEFF = {
            9.86522107443758e-08f, 1.97304421488752e-07f, 9.86522107443758e-08f
        };
        static const std::vector<float> A_COEFF = {
            1.0f, -1.99911142347080f, 0.999111818079639f
        };
    
        // 关键：zi_state 必须是 static，才能记录历史状态实现“在线滤波”
        static std::vector<float> zi_state; 
        
        std::vector<float> filtered_output;
        FilterUtils::CustomOnlineFilter(B_COEFF, A_COEFF, etoco, filtered_output, zi_state);
        // 【增益补偿】对应 MATLAB: (latest_fused_smooth / gain_loss) * 100
    // 根据实际滤波器计算 gain_loss
    const float gain_loss = 0.5572f; //数据集为0.5572,1khz实采数据改为1.0
    for (float &val : filtered_output) {
        val = (val / gain_loss)/10.0f; //根据设备实际测试单位调整，毫伏为*100，微伏为/10
        if (val < 0.0f) val = 0.0f; 
    }
    etoco = std::move(filtered_output);       
    }

    // 【核心改进】：直接调用打包好的宫缩检测逻辑
    // etoco 是经过 PCA 和滤波后的信号段
    // const int step = EHGCoreConfig::GetInstance().GetETOCOOnlineStep();
    const int fs = EHGCoreConfig::GetInstance().GetSamlingFrequency();
    
    ucDetector_.Process(etoco, step, fs, feature);
//     // ... 后续的宫缩检测逻辑保持不变 ...
//     feature.SetETOCOSignal(etoco);
//     if (etoco.empty() || step <= 0) {
//         feature.SetETOCOStrength(0.0f);
//         feature.SetEHGSignal({});
//         return 0;
//     }
    
//     //====================
//     // 宫缩检测逻辑 (对应MATLAB状态机)
//     //====================
//     static int   total_samples_processed = 0;
//     static bool  learning_done           = false;
//     static float baseline                = 0.0f;
//     static float sigma                   = 1.0f;
//     static std::vector<float> warmup_buffer;
    
//     static const float alpha_slow        = 0.0005f;
//     static const float sigma_update_rate = 0.001f;
    
//     static int   uc_state                = 0;
//     static float cont_start_time         = 0.0f;
//     static float current_uc_peak         = 0.0f;

//     const float GLOBAL_SKIP_SEC   = 90.0f;
//     const float WARMUP_PERIOD_SEC = 300.0f;
//     const float min_uc_duration   = 30.0f;
//     const float max_uc_duration   = 120.0f;
//     int fs = EHGCoreConfig::GetInstance().GetSamlingFrequency();

//     // 更新时间流
//     total_samples_processed += step;
//     float current_sim_time = static_cast<float>(total_samples_processed) / fs;

//     // 1. 静默期控制 (输出0)
//     if (current_sim_time < GLOBAL_SKIP_SEC) {
//         std::vector<float> zero_etoco(step, 0.0f);
//         feature.SetETOCOSignal(zero_etoco);
//         feature.SetETOCOStrength(0.0f);
//         goto activation_imaging; // 跳过后续所有计算
//     }
// {
//     float effective_time = current_sim_time - GLOBAL_SKIP_SEC;

//     // 2. 基线追踪与切换逻辑
//     if (effective_time <= WARMUP_PERIOD_SEC) {
//         // --- 【学习期】：动态生长中值 ---
//         warmup_buffer.insert(warmup_buffer.end(), etoco.begin(), etoco.end());
//         baseline = median_copy(warmup_buffer);
//         sigma    = calculate_mad(warmup_buffer, baseline);
//     } else {
//         // --- 【切换与稳定期】 ---
//         if (!learning_done) {
//             // 临界点只执行一次：锁定全局基线并释放内存
//             baseline = median_copy(warmup_buffer);
//             sigma    = calculate_mad(warmup_buffer, baseline);
            
//             std::vector<float>().swap(warmup_buffer); // 彻底释放内存
//             learning_done = true;
//             LOGGER_INFO("学习期结束，锁定全局基线: {:.2f}, sigma: {:.2f}", baseline, sigma);
//         } else {
//             // 稳定期：EMA 极慢更新
//             float current_mean = 0.0f;
//             for (float v : etoco) current_mean += v;
//             current_mean /= etoco.size();

//             baseline = (1.0f - alpha_slow) * baseline + alpha_slow * current_mean;
//             sigma    = (1.0f - sigma_update_rate) * sigma + sigma_update_rate * std::fabs(current_mean - baseline);
//         }
//     }

//     // 3. 尺度映射与非线性切除 (核心缺失补全)
//     float current_scale_factor = 100.0f / std::max(100.0f - baseline, 1.0f);
//     float mean_output = 0.0f;
    
//     for (size_t i = 0; i < etoco.size(); ++i) {
//         float val = (etoco[i] - baseline) * current_scale_factor;
//         if (val < 0.0f) val = 0.0f; // 滤除负值
//         etoco[i] = val;
//         mean_output += val;
//     }
//     mean_output /= etoco.size();

//     // 4. 宫缩状态机
//     float scaled_sigma = sigma; // 注意：MATLAB中直接使用了 sigma
//     float thres_enter  = 0.8f * scaled_sigma;
//     float thres_exit   = 0.6f * scaled_sigma;

//     if (uc_state == 0) {
//         if (mean_output > thres_enter) {
//             uc_state = 1;
//             cont_start_time = current_sim_time;
//             current_uc_peak = mean_output;
//         }
//     } else {
//         float dur = current_sim_time - cont_start_time;
//         current_uc_peak = std::max(current_uc_peak, mean_output);
//         float exit_gate = std::max(thres_exit, current_uc_peak * 0.3f);

//         if (dur > max_uc_duration) {
//             uc_state = 0; // 超时强制复位
//         } else if (mean_output < exit_gate) {
//             if (dur >= min_uc_duration) {
//                 // 生成宫缩事件
//                 UCEvent evt;
//                 evt.startTime = cont_start_time;
//                 evt.endTime   = current_sim_time;
//                 evt.duration  = dur;
//                 feature.AddUCEvent(evt);
                
//                 std::string phase_str = learning_done ? "稳定期" : "学习期";
//                 LOGGER_DEBUG("宫缩检出 [{}] {:.1f}s ~ {:.1f}s (持续: {:.0f}s)", phase_str, cont_start_time, current_sim_time, dur);
//             }
//             uc_state = 0;
//         }
//     }
//     if (current_sim_time > 400.0f && current_sim_time < 401.0f) {
//     printf("T:%.2f | Base:%.4f | Sig:%.4f | Val:%.4f | State:%d\n", 
//             current_sim_time, baseline, sigma, mean_output, uc_state);
// }

//     feature.SetInContraction(uc_state == 1);
//     feature.SetETOCOSignal(etoco); // 将缩放后的 0-100 平滑贴地信号推给前端显示
// }
    activation_imaging:
    //=========================================
    // 激活成像 (Activation Imaging) 计算逻辑
    //=========================================
    activation_imager_.UpdateImage(ehgFiltFinal, fs, GetSpatialKernel(), feature);

    //========================================================
    // 8. 数据输出与 10秒平均强度更新
    //========================================================
     // output_packet 即缩放归一化后的 etoco，此时 etoco 已完成基线减除和尺度映射
     float current_etoco_val = 0.0f;
     if (!etoco.empty()) {
         for (float v : etoco) current_etoco_val += v;
         current_etoco_val /= static_cast<float>(etoco.size());
     }
 
    static int strength_time = 0;
    static float strength_acc = 0.0f;
    strength_time += step;

    if(strength_time < 10 * fs) {
        strength_acc += current_etoco_val * step; 
    } else {
        float final_strength = (strength_time == 0) ? 0.0f : (strength_acc / static_cast<float>(strength_time));
        feature.SetETOCOStrength(final_strength);
        
        strength_acc = 0.0f;
        strength_time = 0;
    }

    // 滤波后的数据输出
    std::vector<float> filt_signal;
    filt_signal.reserve(static_cast<size_t>(actual_len));
    for (int i = win_center; i < win_center + step; i++) {
        filt_signal.push_back(ehgFiltFinal(i, 0));
    }
    // LOGGER_DEBUG("filt_signal size: {}",filt_signal.size()) ;
    feature.SetEHGSignal(filt_signal) ;
    // std::cout << "ehgFiltFinal: " << ehgFiltFinal.rows() << " x " << ehgFiltFinal.cols() << std::endl;
    // // std::cout << "filt_signal size: " << filt_signal.size() << std::endl;
    // // std::cout << "start_row: " << start_row << " total_rows: " << total_rows << std::endl;
    // feature.SetFilteredSignal(filt_signal); 

    //
    // static std::ofstream ofs("etoco_output.txt", std::ios::app); // 追加模式
    // for (float v : etoco) {
    //     ofs << v << "\n";   // 每个值单独一�?
    // }
    // ofs.flush();
    // char cwd[PATH_MAX];
    // if (getcwd(cwd, sizeof(cwd)) != nullptr) {
    //     std::cout << "Current working dir: " << cwd << std::endl;
    // }
    return 0 ;
}

int EHGCoreHelper::DetectFetalMovementDetect(const std::vector<double> &ax,const std::vector<double> &ay,const std::vector<double> &az,const std::vector<double> &gx,const std::vector<double> &gy,const std::vector<double> &gz)
{
    // NOTE: ax,ay,az 都是25的窗口，5的步�?,调用函数返回是否有胎动，如果有胎动返�?1，没有返�?0
    int fs = 50;
    int win_size = int(0.5 * fs);
    int step = int(0.1 * fs);    
    // vector<vector<double>> table;
    // vector<vector<double>> imu;
    // size_t n = ax.size();  // ����6������������ͬ
    // table.reserve(n);

    // for (size_t i = 0; i < n; ++i) {
    //     table.push_back({ax[i], ay[i], az[i], gx[i], gy[i], gz[i]});
    // }
    // imu = downsample(table, 4);
    // MotionDetector detector(fs, win_size, step);
    // auto segments = detector.detect(imu.col(0), imu.col(1), imu.col(2), imu.col(3), imu.col(4), imu.col(5));
    // if(!segments.empty())
    //     return 1;
    // else
    //     return 0 ;
    // }
    int prev_len = 0;  // ѭ�����ʼ��
    MotionDetector detector(fs, win_size, step);
    auto segments = detector.detect(ax, ay, az, gx, gy, gz);
     
        int curr_len = segments.size();
        if (curr_len != prev_len) {
            if (segments.size() >= 2) {
            const auto& seg = segments[segments.size() - 2];
            cout << "Previous motion segment:" << endl;
            cout << "  start: " << seg.start_time
                << "s, end: " << seg.end_time
                << "s, duration: " << seg.duration << "s," 
                <<"number:"<<curr_len-1<<endl;
            } 
            
            prev_len = curr_len;
        }
    if(!segments.empty())
        return 1;
    else
        return 0 ;
}
void EHGCoreHelper::reset_for_next_test()
{
}
bool EHGCoreHelper::SetRuntimeFolder(const std::string &runtimeFolder) 
{
    (void)runtimeFolder;
    return true ;
}

}


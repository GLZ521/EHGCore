//
// Created by lidon on 2025/9/5.
//

#include "extract_etoco.h"

#define TOCO_RMS_WIN_LEN 10
#define TOCO_RMS_STEP_LEN 0.3


void extract_etoco(const MatrixXf & ehg_signal, const int fs, MatrixXf &RmsCurve){
    //int n_samples = ehg_signal.cols();
    int n_samples = ehg_signal.rows();
    int win_len=TOCO_RMS_WIN_LEN*fs;
    int step_len=TOCO_RMS_STEP_LEN*fs;

    int num_win=int(floorf(float(n_samples-win_len)/float(step_len) +1));
    MatrixXf rms_val(num_win,1);
    for(int i = 0; i < num_win; ++i) {
        VectorXf seg = ehg_signal.block(i * step_len,0, win_len, 1);
        rms_val(i,0) = sqrt(seg.array().square().sum() / win_len);
//        RmsCurve.block(0, i * step_len, 1, win_len).setConstant(rms_val);
    }
    MatrixXf temp=MatrixXf::Ones(n_samples,num_win);
    RmsCurve=temp* rms_val ;
    RmsCurve/=n_samples;
}
//
// Created by lidon on 2025/9/5.
//

#include "preprocessUC.h"
#include "FecgDetrFilt.h"
//
//ehgraw: [n_channels,n_samples]
#define MEDFILT_UC_WIN 5

void preprocessUC(const MatrixXf &ehg_raw, const int fs, MatrixXf & ehg_filt_final) {
    // int n_channels = ehg_raw.rows();
    // int n_samples = ehg_raw.cols();
    int n_channels = ehg_raw.cols();
    int n_samples = ehg_raw.rows();
    // cout<<ehg_raw<<endl;
    // cout<<"channel:"<<n_channels<<" samples:"<<n_samples<<endl;
    // cout << "ehg_raw size: " << ehg_raw.rows() << "x" << ehg_raw.cols() << endl;
    ehg_filt_final.resize(n_samples, n_channels);
    for (int i = 0; i < n_channels; i++) {
        //MatrixXf ehg_filter = Medfilt1(ehg_raw.row(i).transpose(), MEDFILT_UC_WIN);
        // cout<<ehg_raw.col()<<endl;
        MatrixXf ehg_filter = Medfilt1(ehg_raw.col(i), MEDFILT_UC_WIN);
        // std::cout<<ehg_filt_final.topRows(20)<<endl;

        Matrix<float,3,1> b1;
        Matrix<float,3,1> a1;
        //b1<<0.099424464720624f,0.0f,-0.099424464720624f;
        //a1<<1.0f,-1.774444160997503f,0.801151070558752f;
        b1<<0.010876420134875f,0.0f,-0.010876420134875f;
        a1<<1.0f,-1.977954287400239f,0.978247159730250f;
        MatrixXf ehg_filter2 = filtfilt(b1, a1, ehg_filter);

        ehg_filt_final.col(i) = ehg_filter2;
        // std::cout<<ehg_filt_final.topRows(20)<<endl;

        ehg_filter.resize(0,0);
        ehg_filter.resize(0,0);
        ehg_filter2.resize(0,0);
    }
}
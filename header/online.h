//
// Created by lidon on 2023/11/21.
//

#ifndef FILE_UTILS_CPP_ONLINE_H
#define FILE_UTILS_CPP_ONLINE_H
#include <cstdlib>
#include <FecgImpArtCanc.h>
#include <FecgDetrFilt.h>
#include <FecgNotchFilt.h>
#include <FecgICAm.h>
#include <FecgInterp.h>
#include <FecgQRSmDet.h>
#include <FecgQRSmCanc.h>
#include <derivative.h>
#include <yanchibaihua3.h>
#include <file_utils.h>
#include "constant.h"
#include "emg_data.h"
#include "FecgQRSfDet.h"

void online(int &fs,int R,const MatrixXf &ECG,const MatrixXf &Qm,const MatrixXf &wm,const MatrixXf &Qf,const MatrixXf &wf,
            MatrixXf &Semf,MatrixXf &Sem,MatrixXf &Sef,MatrixXi &qrsM,MatrixXi &qrsf,int &offline_on,int &mhr,int &fhr,
            float larger,double &ontime,int num_m,int num_f,MatrixXi &RRm,MatrixXi &RRf,MatrixXf &ar_m,MatrixXf &ar_f);
MatrixXi RR_count(const MatrixXi &qrs,MatrixXi &Heart_gap,int fs,int size,int &HR);


#endif //FILE_UTILS_CPP_ONLINE_H

//
// Created by lidon on 2023/11/21.
//

#ifndef FILE_UTILS_CPP_OFFLINE_H
#define FILE_UTILS_CPP_OFFLINE_H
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
#include "online.h"

void file_output(char* loadpath,const MatrixXf array);
void offline(int fs,int R,const MatrixXf &ECG,MatrixXf &Qm,MatrixXf &wm,MatrixXf &Qf,MatrixXf &wf);
#endif //FILE_UTILS_CPP_OFFLINE_H

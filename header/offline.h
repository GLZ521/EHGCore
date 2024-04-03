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
#include "getspike.h"
#include "dis_spike.h"
#include "structCell.h"
#include "cfica.h"

void file_output(char* loadpath,const MatrixXf array);
void offline(int &fs,int R,const MatrixXf &ECG,MatrixXf &Qm,MatrixXf &wm,MatrixXf &Qf,MatrixXf &wf,int &offline_on,float &larger,double &offtime,int &num_m,int &num_f);
void file_input(char* loadpath,MatrixXf &array,int data_length);
void file_input1(const char* loadpath,MatrixXf &array,int data_length,int channel);
#endif //FILE_UTILS_CPP_OFFLINE_H

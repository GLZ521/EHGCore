//
// Created by JasonChen on 2023/11/9.
//

#ifndef ALGORITHM_FILE_UTILS_H
#define ALGORITHM_FILE_UTILS_H

#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <string>
#include <list>
#include <cassert>
#include <vector>
#include <map>
#include "crc_util.h"
#include "constant.h"

#ifdef _WIN32
    #include <sys/types.h>
    #include <direct.h>
    #include <io.h>
    #include <windows.h>
#elif __Linux__ || __APPLE__ || ANDROID
    #include <dirent.h>
    #include <unistd.h>
    #include <sys/stat.h>
    #include <sys/types.h>
#endif
#include <cstdarg>
#include <fstream>
#include "iostream"

using namespace std ;
typedef unsigned  char byte ;

void test_file_utils() ;
string get_current_process_path() ;
string concat_path(string root_path, int n, ...) ;
void parse_dataset(const string dataset_path,bool is_filter,vector<vector<float>> &emg_values ,int channels, int start_channel_id, int imu_channel_id) ;
bool folder_exist(string &folder_path) ;
void make_dir(string &folder_path) ;
void get_matrix_file_row_col(string file_path,int &row, int &col) ;
#endif //ALGORITHM_FILE_UTILS_H

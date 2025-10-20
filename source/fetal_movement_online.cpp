#include <iostream>
#include <fstream>
#include <sstream>
#include <vector>
#include <string>
#include <thread>
#include <chrono>
// #include <io.h>
#include <fcntl.h>
#include "MotionDetector.h"

using namespace std;

// ==================== CSV读取函数 ====================
vector<vector<double>> readCSV(const string &filename) {
    vector<vector<double>> data;
    ifstream file(filename);
    if (!file.is_open()) {
        cerr << " 无法打开文件: " << filename << endl;
        return data;
    }

    string line;
    getline(file, line); // 跳过标题行
    while (getline(file, line)) {
        stringstream ss(line);
        string cell;
        vector<double> row;
        while (getline(ss, cell, ',')) {
            try {
                row.push_back(stod(cell));
            } catch (...) {
                row.push_back(0.0); // 非数字填0
            }
        }
        data.push_back(row);
    }
    file.close();
    return data;
}



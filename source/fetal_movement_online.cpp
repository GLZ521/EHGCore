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

// ==================== CSV��ȡ���� ====================
vector<vector<double>> readCSV(const string &filename) {
    vector<vector<double>> data;
    ifstream file(filename);
    if (!file.is_open()) {
        
        return data;
    }

    string line;
    getline(file, line); // ����������
    while (getline(file, line)) {
        stringstream ss(line);
        string cell;
        vector<double> row;
        while (getline(ss, cell, ',')) {
            try {
                row.push_back(stod(cell));
            } catch (...) {
                row.push_back(0.0); // ��������0
            }
        }
        data.push_back(row);
    }
    file.close();
    return data;
}



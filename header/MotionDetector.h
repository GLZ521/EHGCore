#pragma once
#include <vector>
#include <iostream>
using namespace std;

struct Segment {
    double start_time;
    double end_time;
    double duration;
};
vector<vector<double>> readCSV(const string &filename) ;
class MotionDetector {
private:
    int fs;             // ������
    int win_size;       // �ڲ�������С
    int step;           // �ڲ���������
    double Th_acc;      // ���ٶ���ֵ
    double Th_gyro;     // ���ٶ���ֵ

    // ==== ��ʷ���� ====
    int history_number ;
    
    // ==== ����������ʷ��ʱ���� ====
    vector<double> history_acc_var;
    vector<double> history_gyro_var;
    vector<double> time_axis;

    // ==== �Ƿ��˶�����ʷ��־ ====
    vector<int> history_ismotion;

    // ==== ��ȷ�ϵ��˶��� ====
    vector<Segment> confirmed_segments;

public:
    // ���캯��
    MotionDetector(int fs, int win_size, int step);

    // ���ļ�⺯��
    vector<Segment> detect(const vector<double> &ax,
                           const vector<double> &ay,
                           const vector<double> &az,
                           const vector<double> &gx,
                           const vector<double> &gy,
                           const vector<double> &gz);
};

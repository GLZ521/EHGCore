//
// Created by lidon on 2025/9/6.
//

#include "UCDetection.h"
#include <cmath>
#include <algorithm>
using namespace Eigen;
using namespace std;
std::string intToFixedString(int num) {
    std::stringstream ss;
    ss << std::setw(2) << std::setfill('0') << num;
    return ss.str();
}


//计算宫缩区间段，宫缩次数
void UCResult::UCDetection(MatrixXf &etoco, const int fs, const int start, const int end) {


    int start_time=int(round(start*fs));
    int end_time=int(round(end*fs));

    int n_samples_all = etoco.cols();
    if(start_time > n_samples_all || start_time < 0) start_time=0*fs;
    if(end_time >= n_samples_all || end_time <= 0) end_time=1200*fs-1;

    int n_samples =end_time-start_time+1;
    MatrixXf segment_signal=etoco.middleCols(start_time,n_samples);

    VectorXf time_stamp = VectorXf :: LinSpaced(n_samples,0,n_samples-1);
    time_stamp.array() += start_time;
    time_stamp.array()/=float(fs);

    MatrixXf temp = segment_signal.transpose();

    std::sort(temp.data(),temp.data()+temp.size());
    int middle_index=n_samples/2;

    float baseline = temp(middle_index,0);
    float threshold = baseline + 0.2f * Std1(segment_signal.transpose());

    vector<int> above_index(segment_signal.size()+2,0);
    std::vector<int> diff_above(segment_signal.size()+1,0);
    std::vector<int> start_index;
    std::vector<int> end_index;

    for(int i=1 ;i<above_index.size();++i){
        if(i<=segment_signal.size())
            above_index[i]= segment_signal(0,i-1) > threshold ? 1 : 0;
        diff_above[i-1]=above_index[i]-above_index[i-1];
        if (diff_above[i-1]==1) start_index.push_back(i);
        else if(diff_above[i-1]==-1) end_index.push_back(i-1);
    }

    int min_samples_len = MIN_DURATION_LEN *fs;
    int max_samples_len = MAX_DURATION_LEN * fs;


    std::vector<std::vector<float>> uc_events;

    for(int i=0;i<start_index.size();++i){
        int dur = end_index[i]-start_index[i]+1;
        if (dur >= min_samples_len){
            if(dur > max_samples_len){
                int num_seg = int(ceilf(float(dur)/float(max_samples_len)));
                int seg_len=int(floorf(float(dur)/float(num_seg)));
                for(int k =1 ; k <= num_seg ; k++){
                    int s_index = start_index[i] + (k-1) * seg_len;
                    int e_index = std::min(s_index+seg_len-1, end_index[i]);
                    float sub_dur = float(e_index - s_index +1)/float(fs);
                    uc_events.push_back({time_stamp[s_index],time_stamp[e_index],sub_dur});
                }
            }else{
                float dur_sec = float(dur)/float(fs);
                uc_events.push_back({time_stamp[start_index[i]],time_stamp[end_index[i]],dur_sec});
            }
        }
    }

    std::vector<std::vector<std::string>> uc_events_str;
    float mean_dur=0.0f;
    std::vector<std::string> temp_str(2);
    std::string t_str;
    // cout<<endl;
    for(int i=0;i<uc_events.size();i++){
        std::string a;
        std::string b;
        int minute = int(uc_events[i][0])/60;
        int second = round(int(uc_events[i][0]) % 60);
        t_str=intToFixedString(minute)+':'+intToFixedString(second);
        temp_str[0]=t_str;
        minute = int(uc_events[i][1])/60;
        second = round(int(uc_events[i][1]) % 60);
        t_str=intToFixedString(minute)+':'+intToFixedString(second);
        temp_str[1]=t_str;
        uc_events_str.push_back(temp_str);
        mean_dur+=uc_events[i][2]/float(uc_events.size());
    }
    setUCoutputParam(uc_events_str,uc_events.size(),mean_dur);
}
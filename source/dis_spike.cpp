#include "dis_spike.h"

//y channel * sample
void dis_spike(const MatrixXf &y,float p,MatrixXf & S){
    int win = 5;
    int i = 0;
    int y_cols = y.cols();
    int y_rows = y.rows();
    int N[y_rows];
    int S_y[y_rows];
    for (int m = 0; m < y_rows; ++m) {
        N[m]=1;
    }
    int count = 0;
    int S_size = 0;
//#ifdef OFFLINE_LOG_ON
//    int q = 0;
//    cout<<"q : "<<q<<endl;
//#endif
    while (count < y_rows){
//#ifdef OFFLINE_LOG_ON
//        q++;
//        cout<<"q : "<<q<<endl;
//#endif
        for (int n = i; n < y_rows; ++n) {
            if (N[n]==1){
                S_y[S_size] = n;
                i = n;
                S_size++;
                break;
            }
        }
        MatrixXf  Co=MatrixXf ::Zero(y_rows-i,1);
        for (int j = i; j < y_rows; ++j){
            Co(j-i,0) = 0;
            if (N[j]!=0){
                MatrixXf  s1    =   MatrixXf ::Zero(2*(y_cols-4*win)-1,1);
                MatrixXf  s2    =   MatrixXf ::Zero(2*(y_cols-4*win)-1,1);
//            %xcorr，是指互相关函数
                MatrixXf  a1    =   y.row(i)(seq(2*win,y_cols-2*win-1));
                MatrixXf  a2    =   y.row(j)(seq(2*win,y_cols-2*win-1));
                xcorr(a1,a2,s1,1);
                xcorr(a1,-a2,s2,1);
                if (s1.maxCoeff()>s2.maxCoeff())
                    Co(j-i,0) = s1.maxCoeff();
                else
                    Co(j-i,0) = s2.maxCoeff();
                if (Co(j-i,0)>=p){
                    N[j]=0;
                    count +=1;
                }
            }
        }
//#ifdef OFFLINE_LOG_ON
//        cout<<"i : "<<i<<endl;
//        cout<<"count : "<<count<<endl;
//#endif
    }
    MatrixXf Sy(S_size,y_cols);
    for (int a = 0; a < S_size; ++a) {
        Sy.row(a) = y.row(S_y[a]);
    }
    S = Sy;
}
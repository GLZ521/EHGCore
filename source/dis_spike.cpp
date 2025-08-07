#include "dis_spike.h"
#include "core/common/logger.h"

//int N[48]; // rows:
int S_y[48];// 48
//y channel * sample
void dis_spike(const MatrixXf &y,float p,MatrixXf & S){
    static int win = 5;
    int i = 0;
    int y_cols = y.cols();
    int y_rows = y.rows();
    MatrixXi N=MatrixXi::Ones(48,1);

    int count = 0;
    int S_size = 0;
    int index;
    LOGGER_DEBUG("y_cols : %d\n",y_cols);
    MatrixXf  s1    =   MatrixXf ::Zero(2*(y_cols-4*win)-1,1);
    MatrixXf  s2    =   MatrixXf ::Zero(2*(y_cols-4*win)-1,1);
    MatrixXf  a1    =   MatrixXf ::Zero(y_cols-4*win,1);
    MatrixXf  a2    =   MatrixXf ::Zero(y_cols-4*win,1);
    MatrixXf  a3    =   MatrixXf ::Zero(y_cols-4*win,1);
    float s1max,s2max;
    MatrixXf  Co=MatrixXf ::Zero(y_rows,1);
//    DEBUG_STUB ;
    while (count < y_rows){ // loop 48
#ifdef DISPIKE_LOG_ON
        LOGGER_DEBUG("for1 begin :   ");
#endif
        for (int n = i; n < y_rows; ++n) {
#ifdef DISPIKE_LOG_ON
            LOGGER_DEBUG("n : "<<n);
//            LOGGER_DEBUG("y_rows : "<<y_rows);
#endif
            if (N(n,0)==1){
                S_y[S_size] = n;
                i = n;
                S_size++;
                break;
            }
        }
#ifdef DISPIKE_LOG_ON
        DEBUG("for1 end!!!   ");
        DEBUG("for2 begin :   ");
#endif
        for (int j = i; j < y_rows; ++j){
            index = j - i;
#ifdef DISPIKE_LOG_ON
//            LOGGER_DEBUG(" i addr :: "<<&i<<"    "<<i);
            LOGGER_DEBUG("  j:  "<<j<<"   i:  "<<i<<"   index:  "<<index);
//            LOGGER_DEBUG(" co addr :: "<<&Co(index,0)<<" N addr  "<<&N(j,0));
#endif
            Co(index,0) = 0;
            if (N(j,0)!=0){
//            %xcorr，是指互相关函数
                a1    =   y.row(i)(seq(2*win,y_cols-2*win-1));
                a2    =   y.row(j)(seq(2*win,y_cols-2*win-1));
                xcorr(a1,a2,s1,1);
                a3=a2.array()*(-1.0);
                xcorr(a1,a3,s2,1);
                s1max = s1.maxCoeff();
                s2max = s2.maxCoeff();
                if(isnan(s2max))
                    LOGGER_DEBUG("nan s2");
#ifdef DISPIKE_LOG_ON
                LOGGER_DEBUG(" s2 addr ::"<<&s2max);
                LOGGER_DEBUG(__LINE__<<"  s1.maxCoeff():  "<<s1max<<"   s2.maxCoeff():  "<<s2max);
#endif
                if (s1max>s2max){
                    Co(index,0) = s1max;
                    if(s1max>=p){
                        N(j,0)=0;
                        count +=1;
                    }
                }
                else{
                    Co(index,0) = s2max;
                    if(s2max>=p){
                        N(j,0)=0;
                        count +=1;
                    }
                }
            }
        }
#ifdef DISPIKE_LOG_ON
        LOGGER_DEBUG("for2 end!!!   ");
//        LOGGER_DEBUG("i : "<<i);
//        LOGGER_DEBUG("count : "<<count);
#endif
    }
    MatrixXf Sy(S_size,y_cols);
    for (int a = 0; a < S_size; ++a) {
        Sy.row(a) = y.row(S_y[a]);
    }
    S = Sy;
}
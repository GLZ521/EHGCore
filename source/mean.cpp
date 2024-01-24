
#include <math.h>
#include "Eigen/Dense"
#include "sort.h"
#include <iostream>
using namespace std;
using namespace Eigen;
////平均值
float min(float a, float b){
    if(a<b)
        return a;
    else
        return b;
}
float max(float a, float b){
    if(a<b)
        return b;
    else
        return a;
}
float sign(float a){
    if(a<0)
        return -1;
    else if (a>0)
        return 1;
    else
        return 0;
}
float median(const MatrixXf &x){
    if(x.size()%2==0){
        return float(x(x.size()/2,0)+x(x.size()/2-1,0))/float (2);
    } else{
        return x(x.size()/2,0);
    }
}


//列向量
float Std1(const MatrixXf &x){
    float y=(x.array()-x.col(0).mean()).array().square().sum();
    return sqrt(y/float(x.rows()-1));
}

MatrixXf diff(const MatrixXf &a){
    if(a.size()>1) {
        MatrixXf y = MatrixXf::Zero(a.rows() - 1, a.cols());
        for (int i = 0; i < a.rows() - 1; i++) {
            y.row(i) = a.row(i + 1) - a.row(i);
        }
        return y;
    }else{
        return a;
    }
}

//MatrixXi diffi(const MatrixXi &a){
//    MatrixXi y=MatrixXi ::Zero(a.rows()-1,a.cols());
//    for(int i=0;i<a.rows()-1;i++){
//        y.row(i)=a.row(i+1)-a.row(i);
//    }
//    return y;
//}


float meanMaxSc(Ref<MatrixXf> x,int nel,float percmi,float percma){
    int ii,fi;
    if(nel>=x.size()) return x.maxCoeff();
    MatrixXf maxi=MatrixXf ::Zero(int(floor(float (x.size())/float (nel))),1);
    for(int i=1,j=0;i<=x.size()-nel+1;i+=nel){
        maxi(j++,0)= x.middleRows(i-1,nel).maxCoeff();
    }

    if(percmi<0)
        ii=int(1-percmi);
    else
        ii=1+int (floor(float(maxi.size())*float (percmi)/ float (100)));
    if(percma<0)
        fi=int(maxi.size()+percma);
    else
        fi=int(maxi.size())-int(floor(float (maxi.size())* float (percma)/ float (100)));

    MatrixXi index=MatrixXi ::Zero(maxi.size(),1);
    quicksort(maxi,index,0,int(maxi.size())-1,1);
    index.resize(0,0);
    float a=maxi.middleRows(ii-1,fi-ii+1).mean();
    maxi.resize(0,0);
    return a;
}




float meansc(const MatrixXf &x,int perci,int percf ){
    if(percf==50 && perci==50){
        return median(x);
    }
    int ii=1+int(floor(float(x.size())*float(perci)/ float(100)));
    int fi=int(x.size())-int(floor(float(x.size())* float(percf)/ float(100)));
    MatrixXf vo=x;
    MatrixXi index=MatrixXi ::Zero(x.rows(),x.cols());
    quicksort(vo,index,0,int(vo.rows()-1),1);

    return vo.middleRows(ii-1,fi-ii+1).mean();
}



//float *meanMiMaSc(float *x,int nel,int percmi,int percma,int len){
//    int ii,fi;
//    if(nel>len) {nel=len;return 0;}
//    int len1=floor(float(len)/ float(nel));
//    float *maxi=(float *)malloc(sizeof(float)*len1);
//    float *mini=(float *)malloc(sizeof(float)*len1);
//    for(int i=1,j=0;i<=len-nel+1;i+=nel){
//        maxi[j]= max1(x+i-1,len);
//        mini[j++]=min1(x+i-1,len);
//    }
//    if(percmi<0)
//        ii=1-percmi;
//    else
//        ii=1+floor(float(len1)*float(percmi)/ float(100));
//    if(percma<0)
//        fi=len1+percma;
//    else
//        fi=len1-floor(float(len1)* float(percma)/ float(100));
//
//    //quicksort(maxi,0,len1-1);
//    //quicksort(mini,0,len-1);
//    float y[2];
//    y[0]=mean(mini+ii-1,fi-ii+1);
//    y[1]=mean(maxi+ii-1,fi-ii+1);;
//    return y;
//
//}

void mimaxsc(Ref< MatrixXf >x,int perci,int percf,float &mi,float &ma){
    MatrixXf x0=x;
    MatrixXi index(x.size(),1);
    for(int i=0;i<x.size();i++){
        index(i,0)=i;
    }
    quicksort(x0,index,0,int(x.size()-1),1);
    int ii,fi;
    if(perci<0){
        ii=1-perci;
    } else{
        ii=1+int(floor(x.size()* float(perci)/float(100)));
    }
    if(percf<0)
        fi=int(x.size())+percf;
    else
        fi=int(x.size())-int(floor(float(x.size())* float(percf)/ float(100)));

    mi=x0.middleRows(ii-1,fi-ii+1).minCoeff();
    ma=x0.middleRows(ii-1,fi-ii+1).maxCoeff();
}

float maxsc(const MatrixXf& v,int perc){
    MatrixXf vo=v;
    MatrixXi index(v.rows(),1);
    for(int i=0;i<v.rows();i++){
        index(i,0)=i;
    }
    int fi;
    /*
     * XXX: 主要用于vo排序，index只是跟着vo的值进行排序，不参与排序中的计算。
     * FIXME: index有啥用？后面也没用到这个变量？？？？
     */
    quicksort(vo,index,0,int(v.rows()-1),1);
    if(perc<0){
        fi=int(v.size())+perc;
    }else{
        // XXX: 这里对应的是 1000- (1000*2)/100 = 1000-20 = 980
        fi=int(v.size())-int(floor(float(v.size()*perc)/float(100)));
    }
    /*
     * XXX：因为VO是经过升序（由小到大）排序的，所以是不是可以维护一个fi的最大有序数组，假设max_array，max_array的数组大小远远小于v的数组大小
     * XXX: 每次新来一个值，之需要和max_array对比排序即可？
     * XXX: max_array的对比大小复杂度为O(N)能不能用其他数据结构优化（Binary tree，heap）降到O(logN)或借助其他数据结构降到O（1）
     */
    return vo(fi-1);

}


void  meanMiMaSc(const MatrixXf &v,float nel,int percmi,int percma,float &xmeaMi,float &xmeaMa){
    int v_length = v.rows();
    if(nel>v_length) nel=v_length;
    int j = 0;
    int maxi_length = int(floor(v_length/nel));
    MatrixXf mini(maxi_length,1);
    mini.setZero(maxi_length,1);
    MatrixXf maxi = mini;
    for (int i = 0; i <= v_length-nel; i+=nel) {
        mini(j,0) = v.col(0)(seq(i,i+nel-1)).minCoeff();
        maxi(j,0) = v.col(0)(seq(i,i+nel-1)).maxCoeff();
        j++;
    }
    int ii,fi;

    if(percmi<0)ii=1-percmi;
    else{
        ii = 1 + int(floor(maxi_length*percmi/100));
    }
    if(percma<0)int fi=maxi_length+percma;
    else{
        fi = maxi_length - int(floor(maxi_length*percma/100));
    }
    //需要求出整个mini和maxi后，才能得到xmeaMi,能否不求出整个
    MatrixXi arr2(maxi_length,1);
    arr2.setZero(maxi_length,1);
    quicksort(mini,arr2,0,maxi_length-1,1);
    quicksort(maxi,arr2,0,maxi_length-1,1);
    xmeaMi = mini.col(0)(seq(ii-1,fi-1)).mean();
    xmeaMa = maxi.col(0)(seq(ii-1,fi-1)).mean();
//    cout << "xmeaMi:" << xmeaMi << endl;
//    cout << "xmeaMa:" << xmeaMa << endl;
}


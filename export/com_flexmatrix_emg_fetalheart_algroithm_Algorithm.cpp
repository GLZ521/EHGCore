//
// Created by JasonChen on 2023/11/8.
//
#include "jni.h"

#include <math.h>

#include <android/log.h>

#include <cstdlib>
#include <FecgImpArtCanc.h>
#include <FecgDetrFilt.h>
#include <FecgNotchFilt.h>
#include <FecgICAm.h>
#include <FecgInterp.h>
#include "android_buf.h"

// log标签
#define TAG "heart-rate-jni" // 这个是自定义的LOG的标识
#define LOGD(...) __android_log_print(ANDROID_LOG_DEBUG,TAG ,__VA_ARGS__) // 定义LOGD类型
#define LOGI(...) __android_log_print(ANDROID_LOG_INFO,TAG ,__VA_ARGS__) // 定义LOGI类型
#define LOGW(...) __android_log_print(ANDROID_LOG_WARN,TAG ,__VA_ARGS__) // 定义LOGW类型
#define LOGE(...) __android_log_print(ANDROID_LOG_ERROR,TAG ,__VA_ARGS__) // 定义LOGE类型
#define LOGF(...) __android_log_print(ANDROID_LOG_FATAL,TAG ,__VA_ARGS__) // 定义LOGF类型

void test(){
    double start = clock();
    FILE *ehg;
    MatrixXf ECG(60000,4);
//    MatrixXf Xf(60000,4);
//    MatrixXf X(60000,4);
    MatrixXf test(120000,4);
    MatrixXf Se(60000,4);
    MatrixXf Xd(60000,4);
    int fs = 1000;
    int inter=2;

//    MatrixXf xo(120000,4);

//    if((ehg=fopen("E:/project1/mat_c/FecgDetrFilt/X.txt","r"))==NULL){
    if((ehg=fopen("/sdcard/Android/data/com.flexmatrix.emg.fetalheart/files/emg/data/ECG.txt","r"))==NULL){
        printf("can not open data file\n");
        exit(0);
    }
    LOGI("open success") ;
    float x,y,z,q;
    for (int i=0;i<60000;i++){
        fscanf(ehg,"%f  %f  %f  %f",&x,&y,&z,&q);
        ECG(i,0)=x;
        ECG(i,1)=y;
        ECG(i,2)=z;
        ECG(i,3)=q;
//        X(i,0)=x;
//        X(i,1)=y;
//        X(i,2)=z;
//        X(i,3)=q;
//        printf("ECG为：%f  %f  %f  %f\n",x,y,z,q);
    }
#if 1
    if((ehg=fopen("/sdcard/Android/data/com.flexmatrix.emg.fetalheart/files/emg/data/Seout.txt","r"))==NULL){
        printf("can not open data file\n");
        exit(0);
    }
    for (int i=0;i<120000;i++){
        fscanf(ehg,"%f  %f  %f  %f",&x,&y,&z,&q);
        test(i,0)=x;
        test(i,1)=y;
        test(i,2)=z;
        test(i,3)=q;
//        X(i,0)=x;
//        X(i,1)=y;
//        X(i,2)=z;
//        X(i,3)=q;
//        printf("ECG为：%f  %f  %f  %f\n",x,y,z,q);
    }
#endif

//    double  duration;


    MatrixXf X = FecgImpArtCanc(ECG,fs);////这个函数慢的异常，自己跑的结果在极少数点有e-6误差，按理应该影响不大，但是这里却使后面的结果有较大偏差，需要检查和优化，可以将其先注释，用mat_res文件内的X.txt输入

//    FecgDetrFilt(ECG,fs,Xd);  ////跳过第一个函数，使用X.txt输入，直接从此开始，需将下行注释
    FecgDetrFilt(X,fs,Xd);
//
    MatrixXf Xf=FecgNotchFilt(Xd,fs);

    FecgICAm(Xf,fs,Se);
//    cout<<"fs为："<<fs<<endl;
    MatrixXf xo=FecgInterp(Se,fs,inter);
#if 1
    //    cout<<"fs为："<<fs<<endl;
//    cout<<xo.topRows(20)<<endl;
//    cout<<xo.bottomRows(20)<<endl;
    for (int i = 0; i < 120000; ++i) {
        for (int j = 0; j < 4; ++j) {
            if (abs(xo(i,j) - test(i,j))>=0.0001){
                printf("no! ");
                printf("\n第（%d，%d）个错了，算出来是：%f，    其实是：%f，两者相减结果为：%f\n",i,j,xo(i,j),test(i,j),xo(i,j)-test(i,j));
            }

        }
    }
    double finish   = clock();
    double duration = (double)(finish - start) / CLOCKS_PER_SEC;
    std::cout << "传进去整个循环的时间" << duration << " seconds\n" << std::endl ;
    printf("传进去整个循环的时间%f seconds\n", duration);
#endif
}

extern "C"{

    JNIEXPORT void JNICALL Java_com_flexmatrix_emg_fetalheart_algroithm_Algorithm_test(JNIEnv *env, jclass thiz){
        std::cout.rdbuf(new AndroidBuf);
//        printf("quick cost %f seconds\n", duration);
//        std::cout << "quick cost " << duration << " seconds" << std::endl ;
        test() ;
//    g_quaternion_data[0]=1;
//    g_quaternion_data[1]=0;
//    g_quaternion_data[2]=0;
//    g_quaternion_data[3]=0;
//    g_int_error[0]=0;
//    g_int_error[1]=0;
//    g_int_error[2]=0;
//
//    LOGI("jni-> g_quaternion_data[0]:%f, g_quaternion_data[1]:%f , g_quaternion_data[2]:%f, g_quaternion_data[3]:%f,"
//         "g_int_error[0]:%f g_int_error[1]:%f,g_int_error[2]:%f",
//         g_quaternion_data[0], g_quaternion_data[1], g_quaternion_data[2],g_quaternion_data[3],
//         g_int_error[0], g_int_error[1], g_int_error[2]) ;
    }
}


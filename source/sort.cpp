//
// Created by Administrator on 2023/9/24.
//
#include "Eigen/Dense"
#include "core/common/logger.h"
#include "sort.h"
using namespace Eigen;
//////仅对列向量 type=1 升序，type=0 降序
int getpivot(Ref<MatrixXf> arr1,Ref<MatrixXi> arr2,int left, int right,int type) {//每个循环的条件都是left<right
    float pivot1 = arr1(left,0);
    int pivot2 = arr2(left,0);
    //把最左侧的值赋给支点
    if(type ==1) {
        while (left < right) {
            while (arr1(right, 0) >= pivot1 && left < right) right--;
            arr1(left, 0) = arr1(right, 0);
            arr2(left, 0) = arr2(right, 0);
            while (arr1(left, 0) < pivot1 && left < right) left++;
            arr1(right, 0) = arr1(left, 0);
            arr2(right, 0) = arr2(left, 0);
        }
        arr1(right, 0) = pivot1;// 这里left==right 所以都可以 下同
        arr2(right, 0) = pivot2;
        return left;
    }else if(type ==0){
        while (left < right) {
            while (arr1(right, 0) <= pivot1 && left < right) right--;
            arr1(left, 0) = arr1(right, 0);
            arr2(left, 0) = arr2(right, 0);
            while (arr1(left, 0) > pivot1 && left < right) left++;
            arr1(right, 0) = arr1(left, 0);
            arr2(right, 0) = arr2(left, 0);
        }
        arr1(right, 0) = pivot1;// 这里left==right 所以都可以 下同
        arr2(right, 0) = pivot2;
        return left;
    }else{
        exit(-1);
        LOGGER_DEBUG("type must be 1 or 0 !!!\n");
    }

}

void quicksort(Ref<MatrixXf> arr1,Ref<MatrixXi> arr2,int left, int right,int type)
{
    if (left < right) {
        int pivot = getpivot(arr1,arr2,left, right,type);//找中间位置左右分割
        quicksort(arr1,arr2,left, pivot - 1,type);//处理左边，这里是一个递归的过程
        quicksort(arr1,arr2,pivot + 1, right,type);//处理右边 ，这里是一个递归的过程
    }
}


//arr1是重排后的数组，arr2是记录的位置
int getpivot1(float *arr1,int  left, int right,int type) {   //每个循环的条件都是left<right
    float pivot1 = arr1[left];

    //把最左侧的值赋给支点
    if(type==1){
        while (left < right) {
            while (arr1[right] >= pivot1 && left < right)   right--;
            arr1[left] = arr1[right];

            while (arr1[left] < pivot1&&left < right)   left++;
            arr1[right] = arr1[left];

        }
        arr1[right] = pivot1;// 这里left==right 所以都可以 下同

        return left;
    }else if(type==0){
        while (left < right) {
            while (arr1[right] <= pivot1 && left < right)   right--;
            arr1[left] = arr1[right];

            while (arr1[left] > pivot1&&left < right)   left++;
            arr1[right] = arr1[left];

        }
        arr1[right] = pivot1;// 这里left==right 所以都可以 下同

        return left;
    }else{
        LOGGER_DEBUG("type must be 1 or 0 !!!\n");
        exit(-1);

    }

}

void quicksort_num(float *arr1,int left, int right,int type) {
    if (left < right) {
        int pivot = getpivot1(arr1,  left, right, type);//找中间位置左右分割
        quicksort_num(arr1,  left, pivot - 1, type);//处理左边，这里是一个递归的过程
        quicksort_num(arr1,  pivot + 1, right, type);//处理右边 ，这里是一个递归的过程
    }
}


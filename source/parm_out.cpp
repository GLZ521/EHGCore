//
// Created by lidon on 2023/11/21.
//

#include "parm_out.h"
/**
 * 输出主要参数
 * @param qrsM 计算得到的母亲心电的时间轴上的位置
 * @param qrsf 计算得到的胎儿心电的时间轴上的位置
 * @return RRm 母亲心率变化（RR间隔）
 * @return RRf 胎儿心率变化（RR间隔）
 * @return mhr 母亲心率
 * @return fhr 胎儿心率
 * @author lidongfang
 * @update 2023/11/21
*/


void parm_out(const MatrixXf &qrsM,const MatrixXf &qrsf,MatrixXi &RRm,MatrixXi &RRf,int &mhr,int &fhr){

    //心率变化RR间隔,取5个数据
    RRm=diff(qrsM.bottomRows(3).cast<float>()).cast<int>();
    RRf=diff(qrsf.bottomRows(4).cast<float>()).cast<int>();

    //心率计算
    mhr=int(floor(60.0/RRm.mean()));
    fhr=int(floor(60.0/RRf.mean()));

}
#include "yanchibaihua3.h"
#include "core/common/logger.h"

#include "constant.h"
/////�����������Ⱦ���
////��������һά���飬���һ��ά����
///c��Ϊ��һ�У�r��Ϊ��һ�У�c��r�ĵ�һ��Ԫ�������,lenΪ����ڶ�ά�ĳ���
///matlab������c��r��һ��Ԫ��ʼ����ȣ������ǲ���������������ȱ���r
void toeplitz(const Eigen::MatrixXf &c,const Eigen::MatrixXf &r,Ref<MatrixXf>y) {
    if (r(0,0) != c(0,0)) {
        LOGGER_DEBUG("error!,r[0]!=c[0]");
        exit(-1);
    }
    int i,j;
    for (i = 0; i < y.rows(); i++) {
        for (j = 0; j < y.cols(); j++) {
            if (j > i){
                y(i, j) = r(0,j - i);
            }else if (j < i){
                y(i, j) = c(0,i - j);
            }else{
                y(i, j) = c(0,0);}
        }
    }
}

MatrixXf yanchibaihua3(const MatrixXf &x,int R,float po1,MatrixXf& Q,int& offline_err){
//    if (x.rows()!=CHANNELS || x.cols()!= OFF_WINDOW_SIZE_K){
//        LOGGER_DEBUG("yanchibaihua3 error :input data size is wrong!");
//        LOGGER_DEBUG("input data size is:("<<x.rows()<<","<<x.cols()<<")");
//        LOGGER_DEBUG("(CHANNELS,WINDOW_SIZE*inter) is:("<<CHANNELS<<","<<OFF_WINDOW_SIZE_K<<")");
//        offline_err = 1;
//        return x;
//    }
    if(!x.any() || x.array().isNaN().any()){
        LOGGER_DEBUG("yanchibaihua3 error :input data is all 0!");
        return x;
    }
    if(R!=R_DELAY){
        LOGGER_DEBUG("yanchibaihua3 error :input R is not R_DELAY!");
        LOGGER_DEBUG("input R is{}",R);
        LOGGER_DEBUG("R_DELAY is{}",R_DELAY);
        return x;
    }
    if(po1!=PO){
        LOGGER_DEBUG("yanchibaihua3 error :input po is not po!");
        LOGGER_DEBUG("input po is:{}",po1);
        LOGGER_DEBUG("po is:{}",PO);
        return x;
    }
    int Nsignal =x.rows();
    int Nsample=x.cols();
    MatrixXf xt=MatrixXf ::Zero((2*R+1)*Nsignal,Nsample);
    for(int i=0;i<Nsignal;i++){
        MatrixXf r=MatrixXf::Zero(1,2*R+1);
        MatrixXf c=MatrixXf::Zero(1,Nsample);
        r.leftCols(R+1)=x(i,seq(R,0,Eigen::fix<-1>));
        c.leftCols(x.cols()-R)=x(i,lastN(x.cols()-R));
        toeplitz(r,c,xt.middleRows(i*(2*R+1),2*R+1));
    }
    xt=xt-xt.rowwise().mean()*MatrixXf::Ones(1,Nsample);
    MatrixXf x_cov(Nsignal,Nsignal);
    x_cov=(xt*xt.transpose()).array()/(Nsample-1);
    JacobiSVD<MatrixXf> svd(x_cov, ComputeFullU | ComputeFullV);
    MatrixXf sv=svd.singularValues();
    JacobiSVD<MatrixXf> svd1(x_cov.inverse(), ComputeFullU | ComputeFullV);
    MatrixXf sv1=svd1.singularValues();
    Eigen::SelfAdjointEigenSolver<Eigen::MatrixXf> eigensolver(x_cov);
    MatrixXf lamda=eigensolver.eigenvalues();
    MatrixXf E=eigensolver.eigenvectors();
    // LOGGER_DEBUG("lamda:{}", lamda);
    // LOGGER_DEBUG("E:{}", E);
    x_cov.resize(0,0);
    int trun=floor(float (lamda.size())*float(1-po1));
    MatrixXf w=lamda;
    MatrixXi j(lamda.rows(),lamda.cols());
    for(int i=0;i<lamda.rows();i++){
        j(i,0)=i;
    }
    quicksort(w,j,0,w.size()-1,0);
    MatrixXf E1(E.rows(),trun);
    for(int i=0;i<trun;i++){
        E1.col(i)=E.col(j(i,0));
    }
    MatrixXf D1;
    D1=w.topRows(trun).asDiagonal();
    D1=D1.array().sqrt();
    Q=D1.ldlt().solve(E1.transpose());
    MatrixXf y=Q*xt;
    return y;
}

MatrixXf yanchibaihua(const MatrixXf &x,int R,const MatrixXf &Q,int& offline_on){
//    if (x.rows()!=CHANNELS || x.cols()!= WINDOW_SIZE){
//        LOGGER_DEBUG("yanchibaihua error :input data size is wrong!");
//        LOGGER_DEBUG("input data size is:("<<x.rows()<<","<<x.cols()<<")");
//        LOGGER_DEBUG("(CHANNELS,WINDOW_SIZE*inter) is:("<<CHANNELS<<","<<WINDOW_SIZE<<")");
//        offline_on += 1;
//        return x;
//    }
    if(!x.any() || x.array().isNaN().any()){
        LOGGER_DEBUG("yanchibaihua error :input data is all 0!");
        offline_on += 1;
        return x;
    }
    if(R!=R_DELAY){
        LOGGER_DEBUG("yanchibaihua error :input R is not R_DELAY!");
        LOGGER_DEBUG("input R is{}",R);
        LOGGER_DEBUG("R_DELAY is{}",R_DELAY);
        offline_on += 1;
        return x;
    }
//    if (Q.rows()!=CHANNELS*(2*R_DELAY+1) || Q.cols()!= CHANNELS*(2*R_DELAY+1)){
//        LOGGER_DEBUG("yanchibaihua error :input data size is wrong!");
//        LOGGER_DEBUG("input data size is:("<<Q.rows()<<","<<Q.cols()<<")");
//        LOGGER_DEBUG("(CHANNELS*(2*R_DELAY+1),CHANNELS*(2*R_DELAY+1)) is:("<<CHANNELS*(2*R_DELAY+1)<<","<<CHANNELS*(2*R_DELAY+1)<<")");
//        offline_on += 1;
//        return x;
//    }
    if(!Q.any()){
        LOGGER_DEBUG("yanchibaihua error :input Qf is all 0!");
        offline_on += 1;
        return x;
    }
    int Nsignal =x.rows();
    int Nsample=x.cols();
    MatrixXf xt=MatrixXf ::Zero((2*R+1)*Nsignal,Nsample);
    for(int i=0;i<Nsignal;i++){
        MatrixXf r=MatrixXf::Zero(1,2*R+1);
        MatrixXf c=MatrixXf::Zero(1,Nsample);
        r.leftCols(R+1)=x(i,seq(R,0,Eigen::fix<-1>));
        c.leftCols(x.cols()-R)=x(i,lastN(x.cols()-R));
        toeplitz(r,c,xt.middleRows(i*(2*R+1),2*R+1));
    }
    xt=xt-xt.rowwise().mean()*MatrixXf::Ones(1,Nsample);
    MatrixXf y=Q*xt;
    return y;
}
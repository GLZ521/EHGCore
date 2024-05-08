#include "yanchibaihua3.h"
#include "constant.h"
/////�����������Ⱦ���
////��������һά���飬���һ��ά����
///c��Ϊ��һ�У�r��Ϊ��һ�У�c��r�ĵ�һ��Ԫ�������,lenΪ����ڶ�ά�ĳ���
///matlab������c��r��һ��Ԫ��ʼ����ȣ������ǲ���������������ȱ���r
void toeplitz(const Eigen::MatrixXf &c,const Eigen::MatrixXf &r,Ref<MatrixXf>y) {
    if (r(0,0) != c(0,0)) {
        printf("error!,r[0]!=c[0]");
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
//        cout<<"yanchibaihua3 error :input data size is wrong!"<<endl;
//        cout<<"input data size is:("<<x.rows()<<","<<x.cols()<<")"<<endl;
//        cout<<"(CHANNELS,WINDOW_SIZE*inter) is:("<<CHANNELS<<","<<OFF_WINDOW_SIZE_K<<")"<<endl;
//        offline_err = 1;
//        return x;
//    }
    if(!x.any() || x.array().isNaN().any()){
        cout<<"yanchibaihua3 error :input data is all 0!"<<endl;
        return x;
    }
    if(R!=R_DELAY){
        cout<<"yanchibaihua3 error :input R is not R_DELAY!"<<endl;
        cout<<"input R is"<<R<<endl;
        cout<<"R_DELAY is"<<R_DELAY<<endl;
        return x;
    }
    if(po1!=PO){
        cout<<"yanchibaihua3 error :input po is not po!"<<endl;
        cout<<"input po is:"<<po1<<endl;
        cout<<"po is:"<<PO<<endl;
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
//        cout<<"yanchibaihua error :input data size is wrong!"<<endl;
//        cout<<"input data size is:("<<x.rows()<<","<<x.cols()<<")"<<endl;
//        cout<<"(CHANNELS,WINDOW_SIZE*inter) is:("<<CHANNELS<<","<<WINDOW_SIZE<<")"<<endl;
//        offline_on += 1;
//        return x;
//    }
    if(!x.any() || x.array().isNaN().any()){
        cout<<"yanchibaihua error :input data is all 0!"<<endl;
        offline_on += 1;
        return x;
    }
    if(R!=R_DELAY){
        cout<<"yanchibaihua error :input R is not R_DELAY!"<<endl;
        cout<<"input R is"<<R<<endl;
        cout<<"R_DELAY is"<<R_DELAY<<endl;
        offline_on += 1;
        return x;
    }
//    if (Q.rows()!=CHANNELS*(2*R_DELAY+1) || Q.cols()!= CHANNELS*(2*R_DELAY+1)){
//        cout<<"yanchibaihua error :input data size is wrong!"<<endl;
//        cout<<"input data size is:("<<Q.rows()<<","<<Q.cols()<<")"<<endl;
//        cout<<"(CHANNELS*(2*R_DELAY+1),CHANNELS*(2*R_DELAY+1)) is:("<<CHANNELS*(2*R_DELAY+1)<<","<<CHANNELS*(2*R_DELAY+1)<<")"<<endl;
//        offline_on += 1;
//        return x;
//    }
    if(!Q.any()){
        cout<<"yanchibaihua error :input Qf is all 0!"<<endl;
        offline_on += 1;
        return x;
    }
    int Nsignal =x.rows();
    int Nsample=x.cols();
//    DEBUG(
//            " Nsignal:" << Nsignal
//            <<
//            " Nsample:" << Nsample
//            ) ;
    // R:1
//    DEBUG("ycbh");
    MatrixXf xt=MatrixXf ::Zero((2*R+1)*Nsignal,Nsample); // (row, col) = (48,1000)
//    DEBUG("ycbh");
    for(int i=0;i<Nsignal;i++){
        MatrixXf r=MatrixXf::Zero(1,2*R+1); // (1,3)
        MatrixXf c=MatrixXf::Zero(1,Nsample); // (1,1000)
        r.leftCols(R+1)=x(i,seq(R,0,Eigen::fix<-1>));
        c.leftCols(x.cols()-R)=x(i,lastN(x.cols()-R));
        toeplitz(r,c,xt.middleRows(i*(2*R+1),2*R+1));
    }
//    DEBUG("ycbh");
    xt=xt-xt.rowwise().mean()*MatrixXf::Ones(1,Nsample);
//    DEBUG("ycbh");
//    DEBUG("<Q.rows():   "<<Q.rows()<<"   Q.cols():   "<<Q.cols());
//    DEBUG("<xt.rows():   "<<xt.rows()<<"   xt.cols():   "<<xt.cols());
    MatrixXf y=Q*xt;
//    DEBUG("ycbh");
    return y;
}
//
// Created by lidon on 2023/12/14.
//
#include "cfica.h"
#define fix(x) int((x)>0? floor(x): ceil(x))

int findTransformLength(const int m){
    int m1=2*m;
    int a[4]={2,3,5,7};
    while(true){
        int r=m1;
        for(int i : a){
            while ((r>1) && (r-int(floor(float(r)/float(i)))*i)==0){
                r=r/i;
            }
        }
        if(r==1){
            break;
        }
        m1+=1;
    }
    return m1;
}

//xcorr
//x,y is col vector
//x,y is col vector
//if y0=x0 -> autocorr else -> crosscorr
// xlen must equal to ylen
//option 1==coeff ; 0 nothing
void xcorr(const MatrixXf &x0,const MatrixXf &y0,MatrixXf &out,int option){
    //x == y
    MatrixXf x1=x0;
    MatrixXf y1=y0;
    int len=x0.rows();
    int len1=y0.rows();
    int m=len;
    if(!(x0.array()-y0.array()).any()){
        if(len<=1){
            if(len==0){
                cout<<"error xcorr x==0"<<endl;
                return;
            }else{
                x1=x0.transpose();
                len=x1.rows();
                m=len;
            }
        }
        int mxl=len-1;
        int m2=findTransformLength(m);
        MatrixXcd y11(m2, 1);
        MatrixXcd x11=MatrixXcd ::Zero(m2,1);
        x11.topRows(x1.rows())=x1.cast<double>();
        fftw_plan plan = fftw_plan_dft_2d(1,m2, (fftw_complex *) x11.data(), (fftw_complex*)y11.data(), FFTW_FORWARD, FFTW_ESTIMATE);
        fftw_execute(plan);
        fftw_destroy_plan(plan);
        MatrixXcd y_temp(m2,1);
        y_temp.real()=y11.cwiseAbs2().real();
        y_temp.imag().setZero();
//        cout<<"ytemp:: "<<y_temp<<endl;
        MatrixXcd R1(m2,1);
        fftw_plan inv_plan = fftw_plan_dft_2d(1,m2,(fftw_complex *)y_temp.data(), (fftw_complex *)R1.data(), FFTW_BACKWARD, FFTW_ESTIMATE);
        fftw_execute(inv_plan);
        fftw_destroy_plan(inv_plan);
        MatrixXf R=R1.real().cast<float>();
//        cout<<"R:: "<<R<<endl;
        R=R/m2;
        out=MatrixXf ::Zero(2*mxl+1,1);
        out.topRows(mxl)=R.middleRows(m2-mxl,mxl);
        out.bottomRows(mxl+1)=R.topRows(mxl+1);
        if(option==1){
            float fa=sqrt(x1.array().abs2().sum()*x1.array().abs2().sum());
            out=out.array()/fa;
        }
    }else{//x!=y
        if(len<=1 || len1<=1){
            if(len==0 || len1==0 || len!=len1){
                cout<<"error xcorr x==0 || y==0 || lenx!=leny"<<endl;
                return;
            }else{
                x1=x0.transpose();
                y1=y0.transpose();
                len=x1.rows();
                len1=y1.rows();
                m=len;
            }
        }
        int mxl=len-1;
        int m2=findTransformLength(m);
        MatrixXcd x12(m2, 1);
        MatrixXcd x11=MatrixXcd ::Zero(m2,1);
        x11.topRows(x1.rows())=x1.cast<double>();
        fftw_plan plan = fftw_plan_dft_2d(1,m2, (fftw_complex *) x11.data(), (fftw_complex*)x12.data(), FFTW_FORWARD, FFTW_ESTIMATE);
        fftw_execute(plan);
        MatrixXcd y12(m2, 1);
        MatrixXcd y11=MatrixXcd ::Zero(m2,1);
        y11.topRows(y1.rows())=y1.cast<double>();
        fftw_plan plan1 = fftw_plan_dft_2d(1,m2, (fftw_complex *) y11.data(), (fftw_complex*)y12.data(), FFTW_FORWARD, FFTW_ESTIMATE);
        fftw_execute(plan1);
        MatrixXcd y_temp(m2,1);
        y_temp=x12.array()*y12.conjugate().array();
        MatrixXcd R1(m2,1);
        fftw_plan inv_plan = fftw_plan_dft_2d(1,m2,(fftw_complex *)y_temp.data(), (fftw_complex *)R1.data(), FFTW_BACKWARD, FFTW_ESTIMATE);
        fftw_execute(inv_plan);
        MatrixXf R=R1.real().cast<float>();
        R=R/m2;
        fftw_destroy_plan(plan);
        fftw_destroy_plan(plan1);
        fftw_destroy_plan(inv_plan);
        out=MatrixXf ::Zero(2*mxl+1,1);
        out.topRows(mxl)=R.middleRows(m2-mxl,mxl);
        out.bottomRows(mxl+1)=R.topRows(mxl+1);
        if(option==1){
            float fa=sqrt(x1.array().abs2().sum()*y1.array().abs2().sum());
            out=out.array()/fa;
        }
    }
}




//circshift
//x is a col vector , k is an integer
//%   MOD(x,y) returns x - floor(x./y).*y
//%  REM(x,y)  x - fix(x./y).*y
MatrixXf circShift( const MatrixXf & x,int k){
    int len=x.rows();
    int numDimsX=2;
    MatrixXf p(2,1);
    p<<k,0;
    MatrixXi tmp(len,1);
    for(int i=0;i<len;i++){
        tmp(i,0)=i;
    }
    tmp=tmp.array()-(k-fix(float(k)/float(len))*len);
    MatrixXi idx=tmp.array()-(tmp.array().cast<float>()/float(len)).floor().cast<int>()*len;
    MatrixXf b=x(idx.col(0),0);
    return b;
}




void cfica(const MatrixXf &x,const MatrixXf &refer,int fs,MatrixXf &wout){
//    cout<<"error?"<<endl;
    cout<<"start cfica::"<<endl;
    double start=clock();
    MatrixXf ref=refer/sqrt(refer.array().square().mean());
    int ICnum=x.rows();
    int IClen=x.cols();
    MatrixXi ref0=find_loc(ref.transpose());
//    cout<<"error1?"<<endl;
    MatrixXf w0=x(all,ref0.col(0)).rowwise().mean();
//    cout<<"error?2"<<endl;
    w0=w0/w0.norm();
    MatrixXf w=w0;
    MatrixXf oldw=w;

    float gamma1=10,gamma2=10,mu1=0,mu2=0,OverValue=0.0001,thr1=1;
    int flag=1,loop=1,maxIter=200,decrease=1;

    MatrixXf y=w.transpose()*x;//1*1000
    MatrixXf r=MatrixXf ::Zero(1,2*y.size()-1);//1*1999

    xcorr(y.transpose(),y.transpose(),r,0);
//    cout<<"error?corr"<<endl;
    r=r.transpose().eval();
//    cout<<"error?eval"<<endl;
    r(0,int(floor(r.size()/2.0)))=0;
    MatrixXf r0=r.rightCols(r.size()-int(floor(r.size()/2.0)));
    float thr2=r0.array().square().mean();
    float scalar=thr2;

    MatrixXf gdg2=MatrixXf ::Zero(ICnum,1);
//    cout<<"error?3"<<endl;
    while(flag==1){
        gamma1=gamma1*float(1.02);
        gamma2=gamma2*float(1.02);

        MatrixXf sumgd2=MatrixXf ::Zero(ICnum,1);
        MatrixXf r1=MatrixXf ::Zero(1,2*y.size()-1);
        xcorr(y.transpose(),y.transpose(),r1,0);
        r1=r1.transpose().eval();
        r1(0,int(floor(r.size()/2.0)))=0.0;
        MatrixXf r11=r1.rightCols(r.size()-floor(r1.size()/2.0));

        if(mu2==0){
            gdg2.array()=0;
        }else{
            double start =clock();
            for(int k=1;k<=IClen-1;k++){
//                cout<<"error 313"<<endl;
                MatrixXf tkt = circShift(y.transpose(),-k);
                tkt.bottomRows(k).array()=0;
                MatrixXf tk = circShift(y.transpose(),k);
                tk.topRows(k).array()=0;
                MatrixXf T=tk.array()+tkt.array();
                sumgd2=sumgd2+x*T*r11(0,k);
            }
            double finish   = clock();
            double duration = (double)(finish - start) / CLOCKS_PER_SEC;
            printf("Iclen circ all time is %f seconds\n", duration);
            gdg2=float(-2)*sumgd2/float(IClen);
        }
//        cout<<"error 324"<<endl;
        MatrixXf y1=y.array().tanh().transpose();

        w=(x*y1)/IClen+mu1*(x*ref.transpose())/IClen-mu2*gdg2/scalar;
        w=w/w.norm();
        y=w.transpose()*x;
        float g1=thr1-(y.array()*ref.array()).mean();
        if(g1>0)
            thr1=thr1*float(0.95);
        float g2=(thr2-r11.array().square().mean())/scalar;
        if(g2<0)
            thr2=thr2*float(1.03);
        mu1=max(0,mu1+gamma1*g1);
        mu2=max(0,mu2+gamma2*(g2-float(0.03)));

        float wchange=abs(abs((w.transpose()*oldw)(0,0))-1);
        if(wchange<OverValue){
            cout<<"Converged after " << loop<<" iteration"<<endl;
            flag=0;
        }
        if(loop>=maxIter){
            cout<<"After "<<loop <<" iteration, still cannot convergent."<<endl;
            flag=0;
        }
        if(decrease==1&&loop>=10){
            maxIter=maxIter*10;
            decrease=0;
        }
        oldw=w;
        loop++;
    }
    wout=w.transpose();
    double finish   = clock();
    double duration = (double)(finish - start) / CLOCKS_PER_SEC;
    printf("all time is %f seconds\n", duration);
}
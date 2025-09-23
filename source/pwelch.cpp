
#include "pwelch.h"
#include "core/common/logger.h"

fftw_complex *matrix2fftw(MatrixXf a){
    fftw_complex *temp = (fftw_complex *)malloc(a.size() * sizeof(fftw_complex));
    for(int i=0;i<a.rows();i++){
        temp[i][0]=a(i,0);
        temp[i][1]=0.0;
    }
    
    return temp;
}

void pwelch(MatrixXf x,int fs ,MatrixXf &Px,MatrixXf &Fv){
    int Nx=x.rows();
    int a=floor(Nx/4.5);
    int b=a/2;
    int d=ceil(log2(a));
    int e=pow(2,d);
    int c=std::max(256,e);
    int n=floor(c/2)+1;

    // LOGGER_DEBUG("begin Px.shape is {} * {}",Px.rows(),Px.cols());
    // LOGGER_DEBUG("Fv.shape is {} * {}",Fv.rows(),Fv.cols());

    for(int i=0;i<n;i++){
        Fv(i,0)=float(i)*float(fs)/float(c);
        // if (i<11) {
        //     LOGGER_DEBUG(" fs is {},i is {}, c is {}, Fv(i,0) is {}",fs,i,c,Fv(i,0));
        // }
    }
    
    int k=floor(float(Nx-b)/(a-b));
    int Lmin=a-b;
//    LOGGER_DEBUG(a<<" "<<b<<" "<<c<<" "<<n<<" "<<k<<" "<<Lmin<<" ");
    MatrixXi xstart(k,1);
    for(int i=0;i<k;i++){
        xstart(i,0)=1+i*Lmin;
    }
    MatrixXi xend=xstart.array()+a-1;
//    LOGGER_DEBUG("start::");
//    LOGGER_DEBUG(xstart);
//    LOGGER_DEBUG("xend::");
//    LOGGER_DEBUG(xend);
    MatrixXf in(a,1);
    for(int i=0;i<a;i++){
        in(i,0)=2*Pi*i/float(a-1);
    }
    MatrixXf win=0.54-0.46*(in.array().cos());
//    LOGGER_DEBUG("win::");
//    LOGGER_DEBUG(win);
    float u=win.array().square().mean()*a;
    MatrixXf X=MatrixXf ::Zero(c,1);
    MatrixXf xt=MatrixXf ::Zero(c,1);
    for(int i=1;i<=k;i++){
        // fftw_complex* xin = fftw_alloc_complex(c);
        fftw_complex* yout = fftw_alloc_complex(c);
        xt=MatrixXf ::Zero(c,1);
        xt.topRows(a)=x.middleRows(xstart(i-1,0)-1,xend(i-1,0)-xstart(i-1,0)+1).array()*win.array();
        // xin=matrix2fftw(xt);
        fftw_complex *xin = (fftw_complex *)malloc(xt.size() * sizeof(fftw_complex));
        for(int i=0;i<xt.rows();i++){
            xin[i][0]=xt(i,0);
            xin[i][1]=0.0;
        }
        fftw_plan plan = fftw_plan_dft_1d(c, xin, yout, FFTW_FORWARD, FFTW_ESTIMATE);
        fftw_execute(plan);
//        MatrixXcf yo=fftw2matrix(yout,c);
        MatrixXf Pxx(c,1);
        for(int i=0;i<c;i++){
            Pxx(i,0)=(yout[i][0]*yout[i][0]+yout[i][1]*yout[i][1])/(float(k)*float(u));
        }
//        Pxx=Pxx.array()/k;
        X=X.array()+Pxx.array();
//        LOGGER_DEBUG("X::");
//        LOGGER_DEBUG(X);
        fftw_free(xin);
        fftw_free(yout);
        fftw_destroy_plan(plan);


    }
    
    // fftw_free(yout);
    // fftw_free(xin);
    MatrixXi sel(c/2+1,1);
    for(int i=0;i<sel.size();i++){
        sel(i,0)=i;
    }
    MatrixXf Px_unscaled=X(sel.col(0),0);
    Px=2*Px_unscaled;
    Px.row(0)=Px_unscaled.row(0);
    Px.row(Px.rows()-1)=Px_unscaled.row(Px.rows()-1);
    Px=Px/fs;

    // for(int i=0;i<11;i++){
    //     LOGGER_DEBUG(" i is {},  Px({},0) is {}",i,i,Px(i,0));
    // }
    // LOGGER_DEBUG("end Px.shape is {} * {}",Px.rows(),Px.cols());
    // LOGGER_DEBUG("Fv.shape is {} * {}",Fv.rows(),Fv.cols());
}
#include "FecgImpArtCanc.h"
#include <stdlib.h>
#include "constant.h"
//MatrixXf Medfilt1(MatrixXf x,int m){
//    MatrixXf win=MatrixXf ::Zero(m,1);
//
//    int r=x.rows();
//    MatrixXf y(r,1);
//    int hw=floor(float(m)/float(2));
//    if(m%2==0) {
//        for (int i = 1; i <= r; i++) {
//            if (i<= hw) {
//                win.topRows(i + hw-1) = x.topRows(i + hw-1);
//                MatrixXi index = MatrixXi::Zero(m, 1);
//                quicksort(win, index, 0, m - 1, 1);
//                y(i-1, 0) = median(win);
//            } else if (i + hw-1 < r) {
//                win= x.middleRows(i - hw - 1, 2 * hw);
//                MatrixXi index = MatrixXi::Zero(m, 1);
//                quicksort(win, index, 0, m - 1, 1);
//                y(i-1, 0) = median(win);
//            } else {
//                win.topRows(r-i+hw+1) = x.bottomRows(r-i+hw+1);
//                MatrixXi index = MatrixXi::Zero(m, 1);
//                quicksort(win, index, 0, m - 1, 1);
//                y(i-1, 0) = median(win);
//            }
//        }
//    }else{
//        for (int i = 1; i <= r; i++) {
//            if (i  <= hw) {
//                win.topRows(i + hw) = x.topRows(i + hw);
//                MatrixXi index = MatrixXi::Zero(m, 1);
//                quicksort(win, index, 0, m - 1, 1);
//                y(i-1, 0) = median(win);
//            } else if (i + hw  < r) {
//                win= x.middleRows(i - hw - 1, 2 * hw+1);
//                MatrixXi index = MatrixXi::Zero(m, 1);
//                quicksort(win, index, 0, m - 1, 1);
//                y(i-1, 0) = median(win);
//            } else {
//                win.topRows(r-i+hw+1) = x.bottomRows(r-i+hw+1);
//                MatrixXi index = MatrixXi::Zero(m, 1);
//                quicksort(win, index, 0, m - 1, 1);
//                y(i-1, 0) = median(win);
//            }
//        }
//    }
//    return y;
//}
//
//
//MatrixXf medfilt1mit(MatrixXf x,int m,int nit){
//    int colV;
//    if(x.cols()>x.rows()){
//        x=x.transpose().eval();
//        colV=0;
//    }else{
//        colV=1;
//    }
//    int n=x.size();
//    int m2=int (floor(float(m)/2.0));
//    float xi=median(x.topRows(min(float(n),float(m))));
//    float xf=median(x.bottomRows(min(float(n),float(m))));
//    MatrixXf xt=MatrixXf ::Zero(2*m2+n,1);
//    xt.topRows(m2).array()=xi;
//    xt.bottomRows(m2).array()=xf;
//    xt.middleRows(m2,n)=x;
//    for(int i=0;i<nit;i++){
//        MatrixXf xx=xt;
//        xt=Medfilt1(xx,m);
//        if((xt-xx).all()==0)
//            break;
//    }
//    MatrixXf xmf;
//    if(colV==1){
//        xmf=xt.middleRows(m2,n-2*m2);
//    }else{
//        xmf=xt.middleRows(m2,n-2*m2).transpose();
//    }
//    return xmf;
//}

MatrixXi find0(MatrixXf a){
    MatrixXi b(0,0);
    for(int i=0,j=0;i<a.size();i++){
        if(a(i,0)>0){
            b.conservativeResize(j+1,1);
            b(j++,0)=i;
        }
    }
    return b;
}

/**
 *
 * @param x n*1???????????????????????
 * @param the ???? 4
 * @param wm  ???? 12
 * @param pvsc ???? 2
 * @return
 */
MatrixXf ImpArtElimS(MatrixXf x,float the,int wm,int pvsc){
#ifdef FECGIMPARTCANC_LOG_ON
    cout<<"ImpArtElimS begin"<<endl;
#endif
    int nr=x.rows();
    int nc=x.cols();
    int n;
    if(nc>nr){
        n=nc;
        x=x.transpose().eval();
    }else{
        n=nr;
    }
    MatrixXf xc=x;
    wm=2*int(floor(float(wm)/float(2)))+1;
#ifdef FECGIMPARTCANC_LOG_ON
    cout<<"medfilt1mit begin"<<endl;
#endif
    /*
     * xc?????????????
     * medfilt1mit???xc????????????????wm/2????????wm/2????????
     * medfilt1mit ?????x???????
     * xmed???wm??????1??????????????????????????xmed
     */
    MatrixXf xmed=medfilt1mit(xc,wm,1);
#ifdef FECGIMPARTCANC_LOG_ON
    cout<<"medfilt1mit is right"<<endl;
#endif


    //xc : n*1  xmed: n*1 median
    MatrixXf xad=(xc.array()-xmed.array()).abs();

//    for (int i = 11560; i < 11568; ++i) {
//        printf("xad(%d,1)????????????:%f",i,xad(i,0));
//    }
//    for (int i = 51360; i < 51365; ++i) {
//        printf("xad(%d,1)????????????:%f",i,xad(i,0));
//    }
    MatrixXi a1=find0(xad);
    if (a1.isZero()){
//        return static_cast<Eigen::MatrixXf>(nullptr);
        exit( '0');
    }
    // FIXME: ???????????????
    MatrixXf xad0 = xad(a1.col(0),0);
    // FIXME: ??? maxsc??????,?????????
    /*
     * FIXME: maxsc ????????????pvsc????????????????10???????1000
     * XXX??maxsc: ??xad0??????????????xad0.size() - xad0.size()*pvsc/100???????
     * XXX??maxsc: ????xad0?????????????????????????????????????????????????
     * XXX: ???????1???????1000?????????????????????999?????????xad0?????
     * XXX: maxsc???????xad0.size()*pvsc/100 ????????????????????
     * XXX??????????????????1000????????????????????????
     */
    float xadm=maxsc(xad0,pvsc);

//    printf("xadm????????????:%f",xadm);
//the=4
    MatrixXf in = xad.array()-the*xadm;
    MatrixXi kv=find0(in);
#ifdef FECGIMPARTCANC_LOG_ON
    cout<<"if begin"<<endl;
    cout<<"kv.size:"<<kv.rows()<<"*"<<kv.cols()<<endl;
    cout<<"kv:"<<kv<<endl;
#endif
    // XXX: 有什么作用，该怎么处理
    if(kv.size()!=0){
//        printf("????????????\n");
//        std::cout<<kv<<std::endl;
        int i=1;
        while(i<=kv.size()){
            float iivx = kv(i-1,0);
#ifdef FECGIMPARTCANC_LOG_ON
            cout<<"iivx:"<<iivx<<endl;
#endif
            while(i<kv.size() && kv(i,0)==kv(i-1,0)+1)
                i++;
            float ifvx=kv(i-1,0);
#ifdef FECGIMPARTCANC_LOG_ON
            cout<<"ifvx:"<<ifvx<<endl;
#endif
            float xck=(xc(int(max(iivx-1,0)),0)+xc(int(min(ifvx+1,n-1)),0))/float(2);
#ifdef FECGIMPARTCANC_LOG_ON
            cout<<"xck:"<<xck<<endl;
#endif
            xc.middleRows(iivx,ifvx-iivx+1).array()=xck;
            i++;
        }
    }

    MatrixXf Xb=MatrixXf ::Zero(nr,nc);
    MatrixXf b11(2,1);
    MatrixXf a11(2,1);
    b11<<0.0729596572682667,0.0729596572682667;
    a11<<1,-0.854080685463467;
    // ns为通道数量
    // b1, a1 均为滤波系数// X.col(i) 为每一个通道的肌电数据
    Xb = filtfilt(b11,a11,xc.col(0));


#ifdef FECGIMPARTCANC_LOG_ON
    cout<<"ImpArtElimS is right"<<endl;
#endif
    xmed.resize(0,0);
    xad.resize(0,0);
    xad0.resize(0,0);
    kv.resize(0,0);
    if(nc>nr)
        xc = Xb.transpose().eval();
    return xc;
}



/**???????:
* @param x  60000*4????????60s??????????????????????????????????
* @param fs  ??????????????1000??
* @return  60000*4?????,??????????????????????(????????????)??
*/
MatrixXf FecgImpArtCanc(MatrixXf x,int fs){
    if (x.rows()!=WINDOW_SIZE || x.cols()!= CHANNELS){
        cout<<"FecgImpArtCanc error :input data size is wrong!"<<endl;
        cout<<"input data size is:("<<x.rows()<<","<<x.cols()<<")"<<endl;
        cout<<"(WINDOW_SIZE,CHANNELS) is:("<<WINDOW_SIZE<<","<<CHANNELS<<")"<<endl;
        return x;
    }
    if(!x.any()){
        cout<<"FecgImpArtCanc error :input data is all 0!"<<endl;
        return x;
    }
    if(fs!=FS){
        cout<<"FecgImpArtCanc error :input fs is not FS!"<<endl;
        cout<<"input fs is:"<<fs<<endl;
        cout<<"FS is:"<<FS<<endl;
        return x;
    }
    int ndt=x.rows();
    int ns=x.cols();
////Set the first ten samples to the median of the following three
    int npti=10;
    int nptim=3;
    // ???????????????????
    for(int i=0;i<ns;i++){
        x.block(0,i,npti,1).array()=median(x.block(npti,i,nptim,1));
    }
    float the=4;
    int wm=int(floor(0.06*fs));
    int pvsc=2;
    MatrixXf Xc=MatrixXf ::Zero(ndt,ns);
    for(int i=0;i<ns;i++){
#ifdef FECGIMPARTCANC_LOG_ON
        cout<<"it is "<<i<<" times ImpArtElimS begin:\n"<<endl;
#endif
        // Jason.Chen ??????????????????????????
        Xc.col(i)=ImpArtElimS(x.col(i),the,wm,pvsc);
    }
    return Xc;
}
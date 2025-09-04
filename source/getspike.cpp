#include "getspike.h"
#include "core/common/logger.h"


float spikethresh(const MatrixXf &x0){
    MatrixXf x12=x0;
    if(x0.rows()<x0.cols()){
        x12=x0.transpose();
    }
    MatrixXi ind=MatrixXi ::Zero(x12.rows(),x12.cols());
    quicksort(x12,ind,0,int(x12.rows())-1,1);
    MatrixXf x=x12.topRows(int(floor(float(0.995)*x12.rows())));
    float p=0.5;
    float th=0;
    if((x.array()==1).all() || (x.array()==0).all())
        return 0.5;
    MatrixXf tmp=x.array().abs();
    ind=MatrixXi::Zero(x.rows(),x.cols());
    quicksort(tmp,ind,0,int(x.rows())-1,1);
    float H=median(tmp)/float(0.6754);
    if(H>=x.array().abs().maxCoeff() || H==0){
        H=float(0.001);
    }
    MatrixXf x1=x((find_loc(x.array()-H)).col(0),0);

    if (x1.rows()==0) {
        return 0.5;
    }

    x1((find_loc(x1.array()-float(0.95)*x1.maxCoeff())).col(0),0).array()=float(0.95)*x1.maxCoeff();
    int TT=x1.rows(),seg=201;
    MatrixXf tth(seg-1,1);
    float maxx=x1.maxCoeff()/float(seg);
    for(int i=0;i<seg-1;i++){
        tth(i,0)=maxx*float(i+1);
    }
    MatrixXf g=MatrixXf ::Zero(seg-1,1);
    for(int i=0;i<seg-1;i++){
        float p0=find_loc(x1.array()-tth(i,0)).rows()/float(TT);
        MatrixXi loc1=find_loc(x1.array()-tth(i,0));
        MatrixXi loc2=find_loc(-x1.array()+tth(i,0));
        if(loc1.size()>0 && loc2.size()>0){
            g(i,0)=p0*(1.0-p0)*pow((x1(loc1.col(0),0).mean()-x1(loc2.col(0),0).mean()),2);
        }else{
            g(i,0)=-10000;
        }
    }
    int lo=0,lz,c=1;
    g.maxCoeff(&lo,&lz);
    th=tth(lo-1);
    float t1=10000;
    while(abs(t1-th)>float(0.001) && c<=100){
        t1=th;
        th=x1((find_loc(x1.array()-t1)).col(0),0).mean()*p+x1((find_loc(-x1.array()+t1)).col(0),0).mean()*(1-p);
        c++;
    }
    return th;
}
MatrixXf  squareform(const MatrixXf x){
    int x_length = x.rows();
    MatrixXf D = MatrixXf::Zero(x_length,x_length);
    for (int i = 0; i < x_length; ++i) {
        for (int j = i; j < x_length; ++j) {
            D(i,j) = float (sqrt(float (pow(x(i,0)-x(j,0),2)+ pow(x(i,1)-x(j,1),2))));
            D(j,i) = D(i,j);
        }
    }
    return D;
}

VectorXi MtoV(const MatrixXi x){
    MatrixXi x0;
    if (x.rows()>x.cols())
        x0 = x;
    else
        x0 = x.transpose();
    VectorXi a = x0.col(0);
    return a;
}

MatrixXf isnan(Ref<MatrixXf> x,float y){
    for (int i = 0; i < x.rows(); ++i) {
        for (int j = 0; j < x.cols(); ++j) {
            if (isnan(x(i,j))){
                x(i,j) = y;
            }
        }
    }
    return x;
}

int InthaveZero(const MatrixXi x){
    for (int i = 0; i < x.rows(); ++i) {
        for (int j = 0; j < x.cols(); ++j) {
            if (x(i,j) == 0){
                return 1;
            }
        }
    }
    return 0;
}
/** 得到x与y的差集，即返回在x中的，不在y中的元素。其中x，y都是列向量。
 * */
MatrixXi  setdiff(const MatrixXi &x,const MatrixXi &y){
    int size = 0;
    if(x.size()==0 && y.size()==0){//x=y=0
        MatrixXi out(0,1);
        return out;
    }else if(y.size()==0){//x!=0,y=0
        return x;
    }else if(x.size()==0){//y!=0,x=0
        return y;
    }else{//x,y!=0
        int x_size = x.rows();
        MatrixXi set1(x_size,1);
        int y_size = y.rows();
        int have = 0;
        for (int i = 0; i < x_size; ++i) {
            have = 0;
            for (int j = 0; j < y_size; ++j) {
                if (x(i,0) == y(j,0))
                    have = 1;
            }
            if (have){
                continue;
            }else{
                set1(size,0) = x(i,0);
                size++;
            }
        }
        MatrixXi set = set1.col(0)(seq(0,size-1));
        MatrixXf set_f = set.cast<float>();
        quicksort(set_f,set,0,size-1,1);
        set = set_f.cast<int>();
        return set;
    }
}
/** 得到x与y的并集。其中x，y都是列向量。
 * */
MatrixXi  union1(const MatrixXi x,const MatrixXi y){
    int size = 0;
    int y_size = y.rows();
    MatrixXi set = setdiff(x,y);
    int uni_size = set.rows()+y_size;
    MatrixXi uni(uni_size,1);
    MatrixXf uni_f(uni_size,1);
    uni.col(0)(seq(0,set.rows()-1)) = set;
    uni.col(0)(seq(set.rows(),uni_size-1)) = y;
    uni_f = uni.cast<float>();
    quicksort(uni_f,uni,0,uni_size-1,1);
    uni = uni_f.cast<int>();
    return uni;
}

MatrixXi find_sum_Cd_A(const MatrixXi Cd,const MatrixXi A){
    MatrixXi B(Cd.cols(),1);
    VectorXi A_index(A.size());
    int index = 0;
    for (int i = 0; i < A.size(); ++i) {
        A_index(i) = A(i,0);
    }
    MatrixXi sum  = Cd(A_index,all);
    MatrixXi find = sum.colwise().sum();
    for (int i = 0; i < find.cols(); ++i) {
        if (find(0,i)>=1){
            B(index,0) = i;
            index++;
        }
    }
    return B.topRows(index);
}

MatrixXi  valley_seeking(Ref<MatrixXf> x,float t1,float t2,float t3){
    MatrixXf D = squareform(x);

    int d = D.rows();
    MatrixXf L = MatrixXf::Zero(d,d);
    MatrixXf D1 = D.transpose();
    MatrixXi index = MatrixXi::Zero(d,1);
//    MatrixXf index_f = MatrixXf::Zero(d,0);
    for (int i = 0; i < d; ++i) {
        index(i,0) = i;
//        index_f(i,0) = float (i);
    }
    MatrixXi index1;
    MatrixXf m = MatrixXf::Zero(d,1);
    VectorXi index_v;
    //结果需要行向量，但是排序算法要求输入列向量
    for (int i = 0; i < d; ++i) {
        index1 = index;
        m = D1.row(i).transpose();
        quicksort(m,index1,0,d-1,1);
        index_v = MtoV(index1);
        L(i,index_v) = index.cast<float>().transpose();
    }

    MatrixXf Ltrans = L.transpose();
    MatrixXf Ss = (L.array()+Ltrans.array())/float(2.0);
    MatrixXf Ss1 = Ss.array().pow(float(1)+float(1)/ float (d));
    MatrixXf L1 = (L - L.transpose()).array().abs();
    MatrixXf J = L1.array() / Ss1.array();
    J = isnan(J,0);
    MatrixXf L_s = MatrixXf::Zero(d,d);
    for (int i = 0; i < L.rows(); ++i) {
        index1 = index;
        m = L.row(i).transpose();
        quicksort(m,index1,0,L.rows()-1,1);
        L_s.row(i) = index1.cast<float>().transpose();
    }

    MatrixXf D2 = MatrixXf::Zero(d,d);
    float ka,lb,ki,lj;
    for (int i = 0; i < d; ++i) {
        for (int j = 0; j < d; ++j) {
            if (i==j){
                D(i,j) = 0;
                continue;
            }
            if (L(i,j)<=1){
                ka = 0;
                ki = 0;
            }else{
                index1 = L_s.row(i)(seq(0,int(L(i,j))-2)).cast<int>();
                index_v = MtoV(index1);
                ka = L(i,j)*L(index_v,i).sum();
                ki = L(i,j)*L(i,index_v).sum();
            }
            if (L(j,i)<=1){
                lb = 0;
                lj = 0;
            }else{
                index1 = L_s.row(j)(seq(0,int(L(j,i))-2)).cast<int>();
                index_v = MtoV(index1);
                lb = L(j,i)*L(index_v,j).sum();
                lj = L(j,i)*L(j,index_v).sum();
            }
            D2(i,j) = (ka+lb)/(ki+lj);
        }
    }
    D2 = isnan(D2,1);

    MatrixXi Cd = MatrixXi::Zero(d,d);
    for (int i = 0; i < d; ++i) {
        for (int j = 0; j < d; ++j) {
            if (Ss(i,j)<= t1 && J(i,j)<=t2 && D2(i,j)<=t3)
                Cd(i,j) = 1;
        }
    }

    MatrixXi Total = index.array() + 1;
    int k=1;
    int a;
    MatrixXi A1(1,1);
    MatrixXi A;
    MatrixXi C = MatrixXi::Zero(d,1);
    while (InthaveZero(C)){
        for (int i = 0; i < d; ++i) {
            if (C(i,0) == 0){
                a = Total(i,0)-1;
                break;
            }
        }
        A1(0,0) = a;
        A=A1;
        MatrixXi B = find_loc(Cd(A.col(0),all).colwise().sum().transpose().cast<float>());
        while (setdiff(B,A).size()!=0){
            A = union1(A,B);
            B=find_loc(Cd(A.col(0),all).colwise().sum().transpose().cast<float>());
//            B = find_sum_Cd_A(Cd,A);
        }
        if (A.size()<float (d)/float (50)){
            C(A.col(0),0).array() = -1;
        }else{
            C(A.col(0),0).array()= k;
            k +=1;
        }
    }
    return C;
}

MatrixXi find_L_C_i(const MatrixXi L,const MatrixXi C,int i){
    int index = 0;
    MatrixXi F1(C.size(),1);
    for (int j = 0; j < C.size(); ++j) {
        if (C(j,0)==i){
            F1(index,0) = L(j,0);
            index++;
        }
    }
    return F1.topRows(index);
}
////将列矩阵y拼在列矩阵x后。
MatrixXi merge_i(const MatrixXi &x,const MatrixXi &y){
    if (x.size()==0)
        return y;
    else {
        MatrixXi F(x.size()+y.size(),1);
        F.topRows(x.size()) = x;
        F.bottomRows(y.size()) = y;
        return F;
    }
}


/**函数说明:其中th在本函数中为thres，但是后续没用上，因此这里不做返回。因为F2没用上，所以未返回，F2_size记录F2
 * 的大小和位置。F2_size的大小就是F2数组的细胞数。
* @param x  1*120000的矩阵。
* @param fs  采样率，采样率为2000。
* @param peakinterval 峰间隔，为0.3*fs。
* @param F1_size 形状为n*1，n是F1的细胞个数，用于记录F的大小和位置。F_size的大小就是F1数组的细胞数，F_size的内容就是F1的每个细胞的终止的索引。
 * 例如F_size（0，0）就是第一个细胞终止的索引，F_size（1，0）就是第二个细胞终止的索引。
* @return  F1 形状为m*1，m是F1所有内容个数，返回的就是F1的内容。
*/
//其中x为1*120000的形状
cell getspike(Ref<MatrixXf> x,int fs ,int peakinterval){
    int win = 10;
    int x_jd_length = x.cols();
    MatrixXi arr2;
    arr2.setZero(x_jd_length,1);
    MatrixXf x_jd = x.array().abs().transpose();
    quicksort(x_jd,arr2,0,x_jd_length-1,1);

    float prctile1 = x_jd(int (floor(float(x_jd_length)*float(0.99)+float(0.5)))-1,0);
    float prctile2 = x_jd(int (floor(float(x_jd_length)*float(0.99)+float(0.5))),0) ;
    float prctile = (prctile1 + prctile2)/float(2.0);
    MatrixXf in = (x/prctile).transpose();

    int np = in.rows() + fs ;
    MatrixXf fin(np,in.cols());
    fin.col(0)(seq(0,fs-1)) = in.col(0)(seq(0,fs-1));
    fin.col(0)(seq(fs,np-1)) = in;


    MatrixXf xd =MatrixXf ::Zero(1,1);
    decimate(fin,round(fs/50),xd);
    MatrixXf lbx=Medfilt1(xd,10);

    MatrixXf lb;
    interp(lbx,round(fs/50),lb);


    MatrixXf out = fin - lb.topRows(np);
    MatrixXf out1 = out.bottomRows(in.rows());
    MatrixXf X = out1.transpose();

    MatrixXf yp = X.row(0)(seq(2*win,X.cols()-1-2*win));
    MatrixXf yn = -X.row(0)(seq(2*win,X.cols()-1-2*win));

    float th1 = spikethresh(yp);
    float th2 = spikethresh(yn);
    MatrixXi L;
    float thres;
    if (th1>th2){
        MatrixXi L1;
        findPeaks(yp,th1,peakinterval,L1);
//        findPeaks(yp,18,peakinterval,L2);
//        [~,L1] = findpeaks(yp,'minpeakheight',th1,'MINPEAKDISTANCE',peakinterval);
//        [~,L2] = findpeaks(yp,'minpeakheight',18,'MINPEAKDISTANCE',peakinterval);
//        MatrixXi L3=setdiff(L1,L2);
//        if (!L2.any())
//            LOGGER_DEBUG("L2 is empty!"<<L2);
//        else
//            LOGGER_DEBUG("L2 is not empty!"<<L2);
        L=L1;
        thres=th1;
    }
    else{
        MatrixXi L1i;
        findPeaks(yn,th1,peakinterval,L1i);
//        findPeaks(yn,18,peakinterval,L2i);
//        [~,L1i] = findpeaks(yn,'minpeakheight',th2,'MINPEAKDISTANCE',peakinterval);
//        [~,L2i] = findpeaks(yn,'minpeakheight',18,'MINPEAKDISTANCE',peakinterval);
//        MatrixXi L3i=setdiff(L1i,L2i);
//        if (!L2i.any())
//            LOGGER_DEBUG("L2i is empty!"<<L2i);
//        else
//            LOGGER_DEBUG("L2 is not empty!"<<L2i);
        L=L1i;
        ////x是返回的yc(i,:)
        x=-x;
        X=-X;
        thres=th2;
    }

    L=L.array()+ 2*win;

    if (float(L.size())<float(x_jd_length)/(float(fs)*float(1.5))){
        LOGGER_DEBUG("float(L.size()): {} < float(x_jd_length)/(float(fs)*1.5): {}/({}*1.5)", 
              static_cast<float>(L.size()), x_jd_length, fs);
        LOGGER_DEBUG("Heart rate below 40!!!");
        cell F;
        F.data=MatrixXf ::Zero(0,0);
        F.size=0;
        F.index=0;
        return F;
    }
    cell F1mid;
    F1mid.data=L.cast<float>();
    F1mid.size=L.size();
    F1mid.index=1;
    return F1mid;

//    int left = win*3;
//    int right = win*3;
//    MatrixXf Spike = MatrixXf::Zero(L.size(),left+right+1);
//    for (int i = 0; i < L.size(); ++i) {
//        int pos = L(i,0);
//        if(L(i,0)-left+1<=0){
//            Spike(i,seq(left-pos,left+right)) = X(0,seq(0,pos+right));
//        }else if (L(i,0)+right+1>x_jd_length){
//            Spike(i,seq(0,x_jd_length-pos+left-1)) = X(0,seq(pos-left,x_jd_length-1));
//        }else{
//            Spike.row(i) = x(0,seq(pos-left,pos+right));
//        }
//    }

//    MatrixXf Sc = MatrixXf::Zero(L.size(),2);
//    for (int i = 0; i < L.size(); ++i) {
//        MatrixXf Sc1 = Spike.row(i);
//        float max = Sc1.maxCoeff();
//        float min = Sc1.minCoeff();
//        Sc(i,0) = abs(max - min);
//        Sc(i,1) = sqrt(Sc1.array().square().mean());
//    }


//    MatrixXf Sc = MatrixXf::Zero(L.size(),2);
//    for (int i = 0; i < L.size(); ++i) {
//        MatrixXf Sc1 = Spike.row(i);
//        float max = Sc1.maxCoeff();
//        float min = Sc1.minCoeff();
//        Sc(i,0) = abs(max - min);
//        Sc(i,1) = sqrt(Sc1.array().square().mean());
//    }

//    MatrixXi C = valley_seeking(Sc,17,0.3,3);
//    MatrixXi content;
//    int index = 1;

//    int max_c = C.maxCoeff();
//    F2_size = MatrixXi::Zero(max_c,1);
//    MatrixXi ind=MatrixXi ::Zero(max_c+1,1);
//    cell F1mid[max_c];
//    auto A=(double**)malloc(sizeof (double*));
//    auto F1mid=(celli)malloc(sizeof (celli(MatrixXi)));
//    MatrixXi F1mid_size = MatrixXi::Zero(max_c,1);
//    MatrixXi F1mid = MatrixXi::Zero(max_c*C.size(),1);
//    int size=0;
//    for (int i = 0,j=1; i < max_c; ++i) {
//        content = find_L_C_i(L,C,i+1);
//        if(content.size()>=x_jd_length/fs && content.size()<=x_jd_length*4/fs){
//
//            F1mid[index].data = content.cast<float>();
//            ////F1_size的大小就是原index
////            F1_size = merge_i(F1_size,index);
//            index++;
//
//            size+=content.rows();
//            ind(j++,0)=size;
//        }
//    }
//    MatrixXf tmp(size,1);
//    int k=0;
//    for(int i=0;i<index;i++){
//        for(int j=0;j< F1mid[i].data.rows();j++){
//            tmp(k++,0)=F1mid[i].data(j,0);
//        }


//    }
//    cell F1;
//    F1.data=tmp;
//    F1.size=index;
//    F1.index=ind.topRows(index+1);


}

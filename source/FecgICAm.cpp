
#include "FecgICAm.h"
#include "constant.h"

//定义一个求矩阵每列标准差的函数，其中A为被求列标准差的矩阵，OutputMatrix为求出的列标准差
void Std_col(Ref<MatrixXf> A, VectorXf &OutputMatrix)
{
    //按列求标准差
    int Rows = A.rows();
    int Cols = A.cols();
    //按列求平均值
    MatrixXf A_ColsMean(1,Cols);
    A_ColsMean = A.colwise().mean();
    //矩阵中每一列的值减去其对应的列平均值
    MatrixXf A_std1(Rows,Cols);
    for(int i = 0;i < Rows; i++)
    {
        for(int j = 0;j < Cols; j++)
        {
            A_std1(i,j) = abs(pow((A(i,j) - A_ColsMean(0,j)),2));
        }
    }
    VectorXf A_std2(Cols);
    A_std2 = A_std1.colwise().sum();
    A_std2 = A_std2 / (Rows-1);
    A_std2 = A_std2.array().sqrt();
    OutputMatrix = A_std2;
}

//bool init = false ;
MatrixXf w(48,1) ;
MatrixXf W(48,48);
MatrixXf wOld(48,1);

void coshFpDeIca(const MatrixXf X,Ref<MatrixXf> ica,int &cerr,int &offline_times){
//    if (!init){
//        init  = true ;
//    }
    srand(1);
    static int numVars = X.rows();
    static int numSamples  = X.cols();
    int maxNumIter = 200;
    int iter = 0;
    float absCos;
    cerr = 0;
//#ifdef FecgICAmf_LOG_ON
//    cout << "Q:" << Q << endl;
//#endif
    static int numOfIC = numVars;
//    int a1 = 1;
    static float  epsilon= 0.0001;
    MatrixXf w1(numVars,1);
//#ifdef FecgICAmf_LOG_ON
//    printf("FastIca, cosh , deflationary \n");
//    printf("epsilon=%12.6f \n", epsilon);
//    printf("numVars: %d \n",numVars);
//#endif
//    MatrixXf W(numVars,numVars);
//    W.setZero(numVars,numVars);
    for (int i = 0; i < numVars; ++i) {
        for (int j = 0; j < numVars; ++j) {
            W(i,j) = 0 ;
        }
        w1(i,0) = static_cast<float>(rand()) / RAND_MAX - 0.5;// 1*n
    }

//    MatrixXf w(numVars,1);

//    MatrixXf Tanh;
//    MatrixXf Tanh2;
//    MatrixXf absCos_Matrix;
//    MatrixXf wOld(numVars,1);

//    for (int j = 0; j < numVars; j++) {
//        w1(j,0) = static_cast<float>(rand()) / RAND_MAX - 0.5;// 1*n
//    }
    float n;
//    cout<<"ICA1"<<endl;
    float *tanh_dynamic_array = new float [X.cols()] ; // jason
    float *tanh2_dynamic_array = new float [X.cols()] ;
    for (int ic = 0; ic < numOfIC; ++ic) {

        w = w1;
#ifdef FecgICAmf_LOG_ON
        cout<<"random w is："<<w<<endl;
#endif
        w = w/w.norm();
        for (int j = 0; j < numVars; j++) {
            wOld(j,0) = 0 ;
        }
//        wOld.setZero(numVars,1);
        iter = 0;

        for ( ; iter < maxNumIter+1; ++iter) {
//            absCos_Matrix = w.transpose()*wOld;
//            absCos = absCos_Matrix(0);
//            absCos = abs(absCos);
            // by jason begin
//            float my_absCos = 0 ;
//            for (int m = 0; m < w.rows(); ++m) {
//                my_absCos += w(m,0)*wOld(m,0) ;
//            }
//            my_absCos = abs(my_absCos);
//            DEBUG("absCos:" << absCos << " my_absCos:" << my_absCos) ;
            float absCos = 0 ;
            for (int m = 0; m < w.rows(); ++m) {
                absCos += w(m,0)*wOld(m,0) ;
            }
            absCos = abs(absCos);

            // by jason end
            if (1-absCos < epsilon)
                break;
            wOld = w;
            ///不是这

//            DEBUG(" old w:" << w) ;
            // by jason begin
//            float my_n = 0 ;
//            string s_tanh("\r\nmy:") ;
//            for (int m = 0; m < X.cols(); ++m) {
//                float Tanh_temp =0 ;
//                for (int k = 0; k < X.rows(); ++k) {
//                    Tanh_temp += X(k,m) * w(k,0) ;
//                }
//                tanh_dynamic_array[m] = tanh(Tanh_temp) ;
//
//                tanh2_dynamic_array[m] = 1 - pow(tanh_dynamic_array[m],2) ;
////                my_n += 1 - pow(tanh_dynamic_array[m],2) ;
//                my_n += tanh2_dynamic_array[m] ;
//                if(m < 10) {
//                    s_tanh.append(to_string(tanh_dynamic_array[m])).append(":").append(to_string(tanh2_dynamic_array[m])).append(",");
//                }
//            }
//            // normal 内存消失的很慢。
//            MatrixXf my_w(numVars,1);
//            string s_my_w("\r\n new:") ;
//            for (int m = 0; m < X.rows(); ++m) {
//                float temp = 0 ;
//                for (int k = 0; k < X.cols(); ++k) {
//                    temp += X(m,k)*tanh_dynamic_array[k]  ;/// numSamples - n / numSamples * w(m,1) ;
//                }
//                my_w(m,0) = temp / (float)numSamples - my_n / (float)numSamples * w(m,0) ;
//                if (m < 10){
//                    s_my_w.append(to_string(my_w(m,0))).append(",") ;
//                }
//            }

//            float my_n = 0 ;
//            string s_tanh("\r\nmy:") ;
            for (int m = 0; m < X.cols(); ++m) {
                float Tanh_temp =0 ;
                for (int k = 0; k < X.rows(); ++k) {
                    Tanh_temp += X(k,m) * w(k,0) ;
                }
                tanh_dynamic_array[m] = tanh(Tanh_temp) ;

                tanh2_dynamic_array[m] = 1 - pow(tanh_dynamic_array[m],2) ;
//                my_n += 1 - pow(tanh_dynamic_array[m],2) ;
                n += tanh2_dynamic_array[m] ;
//                if(m < 10) {
//                    s_tanh.append(to_string(tanh_dynamic_array[m])).append(":").append(to_string(tanh2_dynamic_array[m])).append(",");
//                }
            }
            // normal 内存消失的很慢。
//            MatrixXf my_w(numVars,1);
//            string s_my_w("\r\n new:") ;
            for (int m = 0; m < X.rows(); ++m) {
                float temp = 0 ;
                for (int k = 0; k < X.cols(); ++k) {
                    temp += X(m,k)*tanh_dynamic_array[k]  ;/// numSamples - n / numSamples * w(m,1) ;
                }
                w(m,0) = temp / (float)numSamples - n / (float)numSamples * w(m,0) ;
//                if (m < 10){
//                    s_my_w.append(to_string(my_w(m,0))).append(",") ;
//                }
            }
//            DEBUG(" new w:" << w) ;
            // by jason end
//            Tanh = a1*X.transpose()*w;
//            Tanh = Tanh.array().tanh();// VALUE COPY MEMORY  A[10] 4*10
//
//            Tanh2 = 1 - Tanh.array().square();
//            // by jason begin
//            s_tanh.append("\r\nold:") ;
//            for (int k = 0; k < Tanh2.rows(); ++k) {
//                if(k < 10) {
//                    s_tanh.append(to_string(Tanh(k, 0))).append(":").append(to_string(Tanh2(k, 0))).append(",");
//                }
//
//            }
////            DEBUG(s_tanh) ;
//            // by jason end
//            ///不是这
//            n = Tanh2.sum();
//            if (offline_times > 0){
//                DEBUG("-------------->>>>>>ER ICAm coshFpDeIca continue 299<<<<<<--------------");
//                cout<<"w1.rows(): "<<w1.rows()<<"w1.cols(): "<<w1.cols()<<endl;
//                cout<<"w2.rows(): "<<w2.rows()<<"w2.cols(): "<<w2.cols()<<endl;
//                cout<<"w.rows(): "<<w.rows()<<"w.cols(): "<<w.cols()<<endl;
//                continue;
//            }
            ///这已经错了
            w = w - W*W.transpose()*w;
            w = w/w.norm();
        }
        W.col(ic)= w;
        if (1-absCos>=epsilon)
            cerr = 1;
        if(cerr){
            printf("Component=%3d\n",ic+1);
            printf("'numIt=%3d,%9.6f\n",iter+1, 1-absCos);
            printf("  ==> Convergence failure!\n");
        }
    }
    delete [] tanh_dynamic_array ;
    tanh_dynamic_array = nullptr ;
    delete [] tanh2_dynamic_array ;
    tanh2_dynamic_array = nullptr ;
//    if (offline_times > 0){
//        DEBUG("-------------->>>>>>ER ICAm coshFpDeIca<<<<<<--------------");
//        return;
//    }
    ica = W.transpose()*X;
}

void kurtFpDeIca(const MatrixXf X,Ref<MatrixXf> ica,int &cerr,int &offline_times){
    srand(1);
    int numVars = X.rows();
    int numSamples  = X.cols();
    int maxNumIter = 200;
    int iter = 0;
    float absCos;
    cerr = 0;
    int numOfIC = numVars;
    float  epsilon= 0.0001;
#ifdef FecgICAmf_LOG_ON
    printf("FastIca, cosh , deflationary \n");
    printf("epsilon=%12.6f \n", epsilon);
#endif
    MatrixXf W(numVars,numVars);
    W.setZero(numVars,numVars);
    MatrixXf w(numVars,1);
    MatrixXf w1(numVars,1);
    for (int j = 0; j < numVars; j++) {
        w1(j,0) = static_cast<float>(rand()) / RAND_MAX - 0.5;
    }
    MatrixXf ZW3;
    MatrixXf wOld(numVars,1);
    MatrixXf absCos_Matrix;

    for (int ic = 0; ic < numOfIC; ++ic) {
#ifdef FecgICAmf_LOG_ON
        printf("Component=%3d\n",ic);
#endif
        w = w1;
        w = w/w.norm();
        wOld.setZero(numVars,1);
        iter = 0;
        for ( ; iter < maxNumIter+1; ++iter) {
            absCos_Matrix = w.transpose()*wOld;
            absCos = absCos_Matrix(0);
            absCos = abs(absCos);
            if (1-absCos < epsilon)
                break;
            wOld = w;
            ///不是这
            ZW3 = X.transpose()*w;
            ZW3 = ZW3.array().cube();
            w = X*ZW3/numSamples - 3*w;
            ///不是这
//            if (offline_times > 0){
//                DEBUG("-------------->>>>>>ER ICAm coshFpDeIca continue<<<<<<--------------");
//                continue;
//            }
            w = w - W*W.transpose()*w;
            w = w/w.norm();
        }
#ifdef FecgICAmf_LOG_ON
        printf("'numIt=%3d,%9.6f\n",iter+1, 1-absCos);
#endif
        W.col(ic)= w;
        if (1-absCos>=epsilon)
            cerr = 1;
        if(cerr){
            printf("Component=%3d\n",ic+1);
            printf("'numIt=%3d,%9.6f\n",iter+1, 1-absCos);
            printf("  ==> Convergence failure!\n");
        }
    }
//    if (offline_times > 0){
//        DEBUG("-------------->>>>>>ER ICAm kurtFpDeIca<<<<<<--------------");
//        return;
//    }
    ica = W.transpose()*X ;
}

/** 函数说明:
* @param X   60000*4的矩阵，输入已陷波滤波后的混合源信号(每列一个通道信号)。
* @param fs  采样率，采样率为1000。
* @return Ser  60000*4的矩阵,输出ICA独立成分分析后的分离源信号矩阵(每列一个通道信号)。
*/
MatrixXf FecgICAm( MatrixXf & X,int fs,int &offline_err,int &offline_times){

//    MatrixXf X(x_row,x_col);
//    if (X.rows()!=OFF_WINDOW_SIZE_K || X.cols()!= CHANNELS*(2*R_DELAY+1)){
//        cout<<"FecgICAm error :input data size is wrong!"<<endl;
//        cout<<"input data size is:("<<X.rows()<<","<<X.cols()<<")"<<endl;
//        cout<<"(WINDOW_SIZE,CHANNELS) is:("<<OFF_WINDOW_SIZE_K<<","<<CHANNELS*(2*R_DELAY+1)<<")"<<endl;
//        offline_err = 1;
//        return X;
//    }
    if(!X.any() || (X.array().isNaN().any())){
        cout<<"FecgICAm error :input data is all 0 nan!"<<endl;
        offline_err = 1;
        return X;
    }
    if(fs!=FS){
        cout<<"FecgICAm error :input fs is not FS!"<<endl;
        cout<<"input fs is:"<<fs<<endl;
        cout<<"FS is:"<<FS<<endl;
        offline_err = 1;
        return X;
    }
    int ndt = X.rows();
    int ns  = X.cols();
    MatrixXf Se1(ns,ndt);
    /*
     * XXX: 假设X是N*16的矩阵，其中列为通道，行为每个通道的值。
     *  · col_mean为 每行之间的平均值。即可以理解为某一时刻（此时刻每个通道都有一个点），所有通道的平均值。
     */
    VectorXf col_mean = X.colwise().mean();
    VectorXf col_std(ns);
    /**
     * XXX: 求列的标准方差。
     *  · 每个通道的点，减去当前的col_mean 的平方的绝对值，得到新的矩阵。A_std1
     *  · A_std1 矩阵每行的点的总和，构成一维矩阵A_std2
     *  · 一维矩阵的平方，得到最终的结果col_std。rows->1000,rows -> 3
     *  伪代码：
     *      for(int i = 0 ;i < rows;i++){ // 可以把这个循环抽象为每次实时进来一个点，分散到各个数据处理部分去，可以把这个循环优化掉
     *          float col_mean = 0 ;
     *          float col_sum = 0 ;
     *          for(int j = 0 ;j < cols;j++){ // 能不能分散到其他地方去？
     *              float current_point = X(i,j) ;
     *              col_sum+=current_point ;
     *          }
     *          col_mean = col_sum / rows;
     *          float A_std2 = 0 ;
     *          for(int j = 0 ;j < cols;j++){
     *              float current_point = X(i,j) ;
     *              float A_std1 = abs(pow(current_point-col_mean)) ;
     *              A_std2 += A_std1 ;
     *              X(i,j) = current_point - col_mean ;
     *          }
     *          A_std2 = sqrt(A_std2/(rows-1)) // 这个rows有没有什么限制？比如说取10，20，1000一类的
     *          col_std[i] = A_std2 ;
     *          for(int j = 0 ;j < cols;j++){
     *              float current_point = X(i,j) ;
     *               X(i,j) = current_point /col_std[i] ;
     *          }
     *      }
     */
    Std_col(X,col_std);
    for (int i = 0; i < ns; ++i) {
        X.col(i).array() -= col_mean(i);
        X.col(i) =  X.col(i) /col_std(i);
    }
    int cer =0;
    coshFpDeIca(X.transpose(), Se1, cer,offline_times);
    if (cer)
        kurtFpDeIca(X.transpose(), Se1, cer,offline_times);
//    if (offline_times > 0){
//        offline_err++ ;
//        DEBUG("-------------->>>>>>ER ICAm<<<<<<--------------");
//        return MatrixXf ::Zero(1,1);
//    }
    return Se1.transpose();
}
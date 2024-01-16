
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
    //cout << "A_ColsMean:" << endl << A_ColsMean << endl;

    //矩阵中每一列的值减去其对应的列平均值
    MatrixXf A_std1(Rows,Cols);
    for(int i = 0;i < Rows; i++)
    {
        for(int j = 0;j < Cols; j++)
        {
            A_std1(i,j) = abs(pow((A(i,j) - A_ColsMean(0,j)),2));
        }
    }
    //cout << "A_std1:" << endl << A_std1 << endl;

    VectorXf A_std2(Cols);

    A_std2 = A_std1.colwise().sum();
    //cout << "A_std2:" << endl << A_std2 << endl;
    A_std2 = A_std2 / (Rows-1);
    A_std2 = A_std2.array().sqrt();
    //cout << "A_std:" << endl << A_std << endl;
    OutputMatrix = A_std2;
}

void coshFpDeIca(const MatrixXf X,Ref<MatrixXf> ica,int &cerr,Ref<MatrixXf> Q,Ref<MatrixXf> w1){
    srand(1);
    int numVars = X.rows();

    int numSamples  = X.cols();

//    cout<<"numVars:\n"<<numVars<<endl;

    int maxNumIter = 200;
    cerr = 0;
    //构成中心对其的协方差矩阵
    MatrixXf RX = X*X.transpose()/numSamples;
//    cout << "RX:" << RX << endl;
//计算
    SelfAdjointEigenSolver<Eigen::MatrixXf> eigen_solver(RX);

//取出特征值和特征向量
    VectorXf eigenvalues = eigen_solver.eigenvalues();
    MatrixXf E = eigen_solver.eigenvectors();
    MatrixXf D = eigenvalues.asDiagonal();
//    cout << "E:" << E << endl;

//    E = -E;
//    cout << "E:" << E << endl;
//    E.col(1)(seq(0,3)) = -E.col(1)(seq(0,3));
//    cout << "E:" << E << endl;
//    cout << "D:" << D << endl;
    MatrixXf D2 = D.array().sqrt();
    MatrixXf D3_W = D2.inverse()*E.transpose();
//    cout << "D3_W:" << D3_W << endl;
    MatrixXf Z = D3_W*X;
//    printf("no1");
    Q = D3_W;
#ifdef FecgICAmf_LOG_ON
    cout << "Q:" << Q << endl;
#endif
//    cout<<"ica0"<<endl;
    int numOfIC = numVars;
    int a1 = 1;
    float  epsilon= 0.0001;
#ifdef FecgICAmf_LOG_ON
    printf("FastIca, cosh , deflationary \n");
    printf("epsilon=%12.6f \n", epsilon);
    printf("numVars: %d \n",numVars);
#endif
    MatrixXf W(numVars,numVars);
    W.setZero(numVars,numVars);
    MatrixXf ws(numVars,numVars);
#ifdef not_random_number
//    if(numVars==CHANNELS){
//        ws<<0.450129285147175,
//                -0.268861486425712,
//                0.106842583541787,
//                -0.0140175312907003,
//
//                0.391298966148902,
//                0.262096833027395,
//                -0.0435323348316586,
//                -0.481496356751776,
//
//                0.321407164295253,
//                -0.0552966356468058,
//                0.115432348100095,
//                0.291937037427035,
//
//                0.421812970744803,
//                0.238207245810665,
//                -0.323733855505382,
//                -0.0942937869379045;
//    }else if(numVars==(2*R_DELAY+1)*CHANNELS){
//
//        ws<<0.450129285147175,
//                -0.268861486425712,
//                0.106842583541787,
//                -0.0140175312907003,
//                0.391298966148902,
//                0.262096833027395,
//                -0.0435323348316586,
//                -0.481496356751776,
//                0.321407164295253,
//                -0.0552966356468058,
//                0.115432348100095,
//                0.291937037427035,
//
//                0.421812970744803,
//        0.238207245810665,
//        -0.323733855505382,
//        -0.0942937869379045,
//        0.435469699107605,
//        0.416904439913408,
//        -0.0897297930090547,
//        0.393649530913534,
//        -0.442108695215731,
//        -0.147131867783000,
//        0.313166497303758,
//        -0.490138699339076,
//
//                -0.361109118043050,
//                -0.297234781439727,
//                -0.301278257338510,
//        0.103792479193819,
//        -0.227812075030040,
//        -0.301185732238938,
//        -0.484726072970964,
//        0.246785676564429,
//        -0.0549035677120532,
//        0.431814578461665,
//        -0.0340056583245760,
//        -0.0813505322724938,
//
//                0.346221417824325,
//        0.0251524963051724,
//        -0.297352642349613,
//        0.172137468474288,
//        0.338118445052387,
//        -0.480360486135183,
//        0.181277161282135,
//        -0.120518981972002,
//        0.331796017609607,
//        0.00281288399625090,
//        0.209471392703387,
//        -0.0711076346590033,
//
//                -0.195382633130606,
//                -0.310346252452825,
//                -0.306568843594785,
//        0.182223223591384,
//        -0.197235599223391,
//        0.0416738538980876,
//        -0.349127023850235,
//        0.197898481859863,
//        -0.121626999487329,
//        0.360011604886820,
//        0.353655130662768,
//        0.0935629125396816,
//
//                -0.00344755029689714,
//        0.399769175169610,
//        0.321629160735343,
//        0.144910384193844,
//        0.317974340839245,
//        0.160227556441602,
//        -0.158029381729784,
//        -0.210274104143762,
//        -0.158806430585117,
//        0.0340790176266005,
//        0.227113216929677,
//        -0.190709840209042,
//
//                0.338496044938081,
//        0.0680724610077758,
//        -0.129586443367884,
//        0.202739913240377,
//        0.0465711518291062,
//        -0.0551197953270878,
//        0.194567240425548,
//        0.121310130795413,
//        0.294821080200926,
//        0.456843448444877,
//        0.0225903490807078,
//        0.380142207411327,
//
//                -0.327043858724763,
//        0.479746896788841,
//        -0.228552741358200,
//        -0.247670653126010,
//        0.375741899818074,
//        0.237305988465256,
//        -0.363481257740290,
//        -0.488243312646882,
//        0.393897966445253,
//        -0.300861932794262,
//        -0.201276987897786,
//        0.161442576382325,
//
//                -0.215591410250055,
//                -0.0307757147889989,
//                -0.435218877036728,
//        0.488334938277631,
//        0.0827916815612309,
//        -0.0765037431489493,
//        0.0155117521407628,
//        -0.166048520028241,
//        -0.0670934038932709,
//        -0.274050131855554,
//        0.0798068732495990,
//        0.260365009804344,
//
//                0.0298231167160661,
//        0.140526498989835,
//        -0.290930595561580,
//        -0.120181629649209,
//        0.283328649867713,
//        0.180845751397230,
//        -0.0389048733433011,
//        0.0678287124288343,
//        0.294210651372615,
//        -0.440817406528929,
//        0.102869085666992,
//        -0.449731196253127,
//
//                -0.0846251395567773,
//                -0.195001322996508,
//        0.374367171587626,
//        -0.484990501323384,
//        0.267950390011141,
//        0.470844939255623,
//        0.490082592613063,
//        0.288861692233753,
//        -0.0613414662290880,
//        -0.00168869655151954,
//        -0.286036668403834,
//        0.143492287885350,
//
//                -0.179964422533503,
//        0.460098600369011,
//        0.226631766641898,
//        -0.0880467918313552,
//        0.244565783106155,
//        -0.232052749290626,
//        -0.0600756904346584,
//        0.433380108189590,
//        0.183332324338485,
//        -0.287440135661263,
//        0.339238240336195,
//        0.128784600024074;
//    }

//    MatrixXf ws(CHANNELS,CHANNELS);

//    ws<<0.450129285147175,
//            -0.268861486425712,
//            0.106842583541787,
//            -0.0140175312907003,
//
//            0.391298966148902,
//            0.262096833027395,
//            -0.0435323348316586,
//            -0.481496356751776,
//
//            0.321407164295253,
//            -0.0552966356468058,
//            0.115432348100095,
//            0.291937037427035,
//
//            0.421812970744803,
//            0.238207245810665,
//            -0.323733855505382,
//            -0.0942937869379045;
#endif
    MatrixXf w(numVars,1);
    MatrixXf Tanh;
    MatrixXf Tanh2;
    float n;
//    cout<<"ICA1"<<endl;
    for (int ic = 0; ic < numOfIC; ++ic) {
        printf("Component=%3d\n",ic+1);
        for (int j = 0; j < numVars; j++) {
            w(j,0) = static_cast<float>(rand()) / RAND_MAX - 0.5;
        }
#ifdef FecgICAmf_LOG_ON
        cout<<"random w is："<<w<<endl;
#endif
//            w=ws.col(ic);
//        w = ws.row(ic).transpose();
//        cout<<"w1:\n"<<w<<endl;
        w = w/w.norm();
//        cout<<"w2:\n"<<w<<endl;
        MatrixXf wOld(numVars,1);
        wOld.setZero(numVars,1);
        int iter = 0;
        float absCos;
        for ( ; iter < maxNumIter+1; ++iter) {
            MatrixXf absCos_Matrix = w.transpose()*wOld;
            absCos=absCos_Matrix(0);
            absCos = abs(absCos);
            if (1-absCos < epsilon)break;
            wOld = w;

            Tanh = a1*Z.transpose()*w;
            Tanh = Tanh.array().tanh();

//            cout<<"Tanh:\n"<<Tanh.col(0)(seq(0,5)) <<endl;

            Tanh2 = 1 - Tanh.array().square();
            n = Tanh2.sum();
            w = (Z*Tanh)/numSamples - a1*n/numSamples*w;

//            cout<<"w1:\n"<<w<<endl;

            w = w - W*W.transpose()*w;
            w = w/w.norm();

//            cout<<"w2:\n"<<w<<endl;
        }
        printf("'numIt=%3d,%9.6f\n",iter+1, 1-absCos);
        W.col(ic)= w;
        if (1-absCos>=epsilon) cerr = 1;
        if(cerr)printf("  ==> Convergence failure!\n");
    }

//    MatrixXf Ae = E*D2*W;
    ica = W.transpose()*Z;
    w1  = W.transpose();
//    cout << "ica:" << ica.transpose() << endl;
}

void kurtFpDeIca(const MatrixXf X,Ref<MatrixXf> ica,int &cerr,Ref<MatrixXf> Q,Ref<MatrixXf> w1){
    srand(1);
    int numVars = X.rows();
    int numSamples  = X.cols();
    int maxNumIter = 200;
    cerr = 0;
    //构成中心对其的协方差矩阵
    MatrixXf RX = X*X.transpose()/numSamples;

//计算
    SelfAdjointEigenSolver<Eigen::MatrixXf> eigen_solver(RX);

//取出特征值和特征向量
    VectorXf eigenvalues = eigen_solver.eigenvalues();
    MatrixXf E = eigen_solver.eigenvectors();
    MatrixXf D = eigenvalues.asDiagonal();

    MatrixXf D2 = D.array().sqrt();
    MatrixXf D3_W = D2.inverse()*E.transpose();
    MatrixXf Z = D3_W*X;
    Q = D3_W;
    int numOfIC = numVars;
    float  epsilon= 0.0001;
#ifdef FecgICAmf_LOG_ON
    printf("FastIca, cosh , deflationary \n");
    printf("epsilon=%12.6f \n", epsilon);
#endif
    MatrixXf W(numVars,numVars);
    W.setZero(numVars,numVars);
    MatrixXf w(numVars,1);
#ifdef not_random_number
//    MatrixXf ws(numVars,numVars);
    ////这里是为了保证和matlab每次随机生成的数相同，使得到的结果相同。matlab中每次用rand('state',0);重置了生成随机数状态。
    ////并且matlab生成随机数只取用了前16个，因此这里保留了要用的随机数，用于后续计算结果与matlab保持一致。
//    ws<<0.450129285147175,
//            -0.268861486425712,
//            0.106842583541787,
//            -0.0140175312907003,
//
//            0.391298966148902,
//            0.262096833027395,
//            -0.0435323348316586,
//            -0.481496356751776,
//
//            0.321407164295253,
//            -0.0552966356468058,
//            0.115432348100095,
//            0.291937037427035,
//
//            0.421812970744803,
//            0.238207245810665,
//            -0.323733855505382,
//            -0.0942937869379045;
#endif

    MatrixXf ZW3;

    for (int ic = 0; ic < numOfIC; ++ic) {
#ifdef FecgICAmf_LOG_ON
        printf("Component=%3d\n",ic);
#endif
        for (int j = 0; j < numVars; j++) {
            w(j,0) = static_cast<float>(rand()) / RAND_MAX - 0.5;
//#ifdef FecgICAmf_LOG_ON
//            cout<<"j is:"<<j<<endl;
//            cout<<"random w(j,0) is："<<w(j,0)<<endl;
//            cout<<"random w is："<<w<<endl;
//#endif
        }

//        w = ws.row(ic).transpose();
        w = w/w.norm();
        MatrixXf wOld(numVars,1);
        wOld.setZero(numVars,1);
        int iter = 0;
        float absCos;
        for ( ; iter < maxNumIter+1; ++iter) {
            MatrixXf absCos_Matrix = w.transpose()*wOld;
            absCos = absCos_Matrix(0);
            absCos = abs(absCos);
            if (1-absCos < epsilon)break;
            wOld = w;

            ZW3 = Z.transpose()*w;
            ZW3 = ZW3.array().cube();
            w = Z*ZW3/numSamples - 3*w;

            w = w - W*W.transpose()*w;
            w = w/w.norm();
        }
#ifdef FecgICAmf_LOG_ON
        printf("'numIt=%3d,%9.6f\n",iter+1, 1-absCos);
#endif
        W.col(ic)= w;
        if (1-absCos>=epsilon) cerr = 1;
        if(cerr)printf("  ==> Convergence failure!\n");
    }

//    MatrixXf Ae = E*D2*W;
    ica = W.transpose()*Z ;
    w1  = W.transpose();
}

/** 函数说明:
* @param X   60000*4的矩阵，输入已陷波滤波后的混合源信号(每列一个通道信号)。
* @param fs  采样率，采样率为1000。
* @return Ser  60000*4的矩阵,输出ICA独立成分分析后的分离源信号矩阵(每列一个通道信号)。
*/
MatrixXf FecgICAm(Ref<MatrixXf> X,int fs,Ref<MatrixXf> Qm,Ref<MatrixXf> wm){

//    MatrixXf X(x_row,x_col);
    if (X.rows()!=WINDOW_SIZE || X.cols()!= CHANNELS){
        cout<<"FecgICAm error :input data size is wrong!"<<endl;
        cout<<"input data size is:("<<X.rows()<<","<<X.cols()<<")"<<endl;
        cout<<"(WINDOW_SIZE,CHANNELS) is:("<<WINDOW_SIZE<<","<<CHANNELS<<")"<<endl;
        return X;
    }
    if(!X.any()){
        cout<<"FecgICAm error :input data is all 0!"<<endl;
        return X;
    }
    if(fs!=FS){
        cout<<"FecgICAm error :input fs is not FS!"<<endl;
        cout<<"input fs is:"<<fs<<endl;
        cout<<"FS is:"<<FS<<endl;
        return X;
    }

//    printf("\n --------------------------------------------------------- \n");
//    [progpath, progname] = fileparts(which(mfilename));
//    fprintf("Program: %s,  record name: %s\n", progname, cName);

    int ndt = X.rows();
    int ns  = X.cols();

    MatrixXf Se1(ns,ndt);

    // FIXME: 此变量在上下文中没有用到，是干嘛用的？
    float vtime[ndt];
    for (int i = 0; i < ndt; i++) {
        vtime[i] = float(i+1.0)/float(fs) ;
    }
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
    coshFpDeIca(X.transpose(), Se1, cer, Qm, wm);
    if (cer)kurtFpDeIca(X.transpose(), Se1, cer, Qm, wm);
    return Se1.transpose();
}

void coshFpDeIcaf(const MatrixXf X,Ref<MatrixXf> ica,int &cerr){
    srand(1);
    int numVars = X.rows();

    int numSamples  = X.cols();

//    cout<<"numVars:\n"<<numVars<<endl;

    int maxNumIter = 200;
    cerr = 0;
    MatrixXf Z = X;
//    cout<<"ica0"<<endl;
    int numOfIC = numVars;
    int a1 = 1;
    float  epsilon= 0.0001;
#ifdef FecgICAmf_LOG_ON
    printf("FastIca, cosh , deflationary \n");
    printf("epsilon=%12.6f \n", epsilon);
    printf("numVars: %d \n",numVars);
#endif
    MatrixXf W(numVars,numVars);
    W.setZero(numVars,numVars);
    MatrixXf ws(numVars,numVars);
#ifdef not_random_number
    //    if(numVars==CHANNELS){
//        ws<<0.450129285147175,
//                -0.268861486425712,
//                0.106842583541787,
//                -0.0140175312907003,
//
//                0.391298966148902,
//                0.262096833027395,
//                -0.0435323348316586,
//                -0.481496356751776,
//
//                0.321407164295253,
//                -0.0552966356468058,
//                0.115432348100095,
//                0.291937037427035,
//
//                0.421812970744803,
//                0.238207245810665,
//                -0.323733855505382,
//                -0.0942937869379045;
//    }else if(numVars==(2*R_DELAY+1)*CHANNELS){
//
//        ws<<0.450129285147175,
//                -0.268861486425712,
//                0.106842583541787,
//                -0.0140175312907003,
//                0.391298966148902,
//                0.262096833027395,
//                -0.0435323348316586,
//                -0.481496356751776,
//                0.321407164295253,
//                -0.0552966356468058,
//                0.115432348100095,
//                0.291937037427035,
//
//                0.421812970744803,
//        0.238207245810665,
//        -0.323733855505382,
//        -0.0942937869379045,
//        0.435469699107605,
//        0.416904439913408,
//        -0.0897297930090547,
//        0.393649530913534,
//        -0.442108695215731,
//        -0.147131867783000,
//        0.313166497303758,
//        -0.490138699339076,
//
//                -0.361109118043050,
//                -0.297234781439727,
//                -0.301278257338510,
//        0.103792479193819,
//        -0.227812075030040,
//        -0.301185732238938,
//        -0.484726072970964,
//        0.246785676564429,
//        -0.0549035677120532,
//        0.431814578461665,
//        -0.0340056583245760,
//        -0.0813505322724938,
//
//                0.346221417824325,
//        0.0251524963051724,
//        -0.297352642349613,
//        0.172137468474288,
//        0.338118445052387,
//        -0.480360486135183,
//        0.181277161282135,
//        -0.120518981972002,
//        0.331796017609607,
//        0.00281288399625090,
//        0.209471392703387,
//        -0.0711076346590033,
//
//                -0.195382633130606,
//                -0.310346252452825,
//                -0.306568843594785,
//        0.182223223591384,
//        -0.197235599223391,
//        0.0416738538980876,
//        -0.349127023850235,
//        0.197898481859863,
//        -0.121626999487329,
//        0.360011604886820,
//        0.353655130662768,
//        0.0935629125396816,
//
//                -0.00344755029689714,
//        0.399769175169610,
//        0.321629160735343,
//        0.144910384193844,
//        0.317974340839245,
//        0.160227556441602,
//        -0.158029381729784,
//        -0.210274104143762,
//        -0.158806430585117,
//        0.0340790176266005,
//        0.227113216929677,
//        -0.190709840209042,
//
//                0.338496044938081,
//        0.0680724610077758,
//        -0.129586443367884,
//        0.202739913240377,
//        0.0465711518291062,
//        -0.0551197953270878,
//        0.194567240425548,
//        0.121310130795413,
//        0.294821080200926,
//        0.456843448444877,
//        0.0225903490807078,
//        0.380142207411327,
//
//                -0.327043858724763,
//        0.479746896788841,
//        -0.228552741358200,
//        -0.247670653126010,
//        0.375741899818074,
//        0.237305988465256,
//        -0.363481257740290,
//        -0.488243312646882,
//        0.393897966445253,
//        -0.300861932794262,
//        -0.201276987897786,
//        0.161442576382325,
//
//                -0.215591410250055,
//                -0.0307757147889989,
//                -0.435218877036728,
//        0.488334938277631,
//        0.0827916815612309,
//        -0.0765037431489493,
//        0.0155117521407628,
//        -0.166048520028241,
//        -0.0670934038932709,
//        -0.274050131855554,
//        0.0798068732495990,
//        0.260365009804344,
//
//                0.0298231167160661,
//        0.140526498989835,
//        -0.290930595561580,
//        -0.120181629649209,
//        0.283328649867713,
//        0.180845751397230,
//        -0.0389048733433011,
//        0.0678287124288343,
//        0.294210651372615,
//        -0.440817406528929,
//        0.102869085666992,
//        -0.449731196253127,
//
//                -0.0846251395567773,
//                -0.195001322996508,
//        0.374367171587626,
//        -0.484990501323384,
//        0.267950390011141,
//        0.470844939255623,
//        0.490082592613063,
//        0.288861692233753,
//        -0.0613414662290880,
//        -0.00168869655151954,
//        -0.286036668403834,
//        0.143492287885350,
//
//                -0.179964422533503,
//        0.460098600369011,
//        0.226631766641898,
//        -0.0880467918313552,
//        0.244565783106155,
//        -0.232052749290626,
//        -0.0600756904346584,
//        0.433380108189590,
//        0.183332324338485,
//        -0.287440135661263,
//        0.339238240336195,
//        0.128784600024074;
//    }

//    MatrixXf ws(CHANNELS,CHANNELS);

//    ws<<0.450129285147175,
//            -0.268861486425712,
//            0.106842583541787,
//            -0.0140175312907003,
//
//            0.391298966148902,
//            0.262096833027395,
//            -0.0435323348316586,
//            -0.481496356751776,
//
//            0.321407164295253,
//            -0.0552966356468058,
//            0.115432348100095,
//            0.291937037427035,
//
//            0.421812970744803,
//            0.238207245810665,
//            -0.323733855505382,
//            -0.0942937869379045;
#endif
    MatrixXf w(numVars,1);
    MatrixXf Tanh;
    MatrixXf Tanh2;
    float n;
//    cout<<"ICA1"<<endl;
    for (int ic = 0; ic < numOfIC; ++ic) {

#ifdef FecgICAmf_LOG_ON
        printf("Component=%3d\n",ic+1);
#endif
        for (int j = 0; j < numVars; j++) {
            w(j,0) = static_cast<float>(rand()) / RAND_MAX - 0.5;
        }
#ifdef FecgICAmf_LOG_ON
        cout<<"random w is："<<w<<endl;
#endif
//            w=ws.col(ic);


//        w = ws.row(ic).transpose();
//        cout<<"w1:\n"<<w<<endl;

        w = w/w.norm();
//        cout<<"w2:\n"<<w<<endl;

        MatrixXf wOld(numVars,1);
        wOld.setZero(numVars,1);
        int iter = 0;
        float absCos;
        for ( ; iter < maxNumIter+1; ++iter) {
            MatrixXf absCos_Matrix = w.transpose()*wOld;
            absCos=absCos_Matrix(0);
            absCos = abs(absCos);
            if (1-absCos < epsilon)break;
            wOld = w;

            Tanh = a1*Z.transpose()*w;
            Tanh = Tanh.array().tanh();

//            cout<<"Tanh:\n"<<Tanh.col(0)(seq(0,5)) <<endl;

            Tanh2 = 1 - Tanh.array().square();
            n = Tanh2.sum();
            w = (Z*Tanh)/numSamples - a1*n/numSamples*w;

//            cout<<"w1:\n"<<w<<endl;

            w = w - W*W.transpose()*w;
            w = w/w.norm();

//            cout<<"w2:\n"<<w<<endl;
        }
#ifdef FecgICAmf_LOG_ON
        printf("'numIt=%3d,%9.6f\n",iter+1, 1-absCos);
#endif
        W.col(ic)= w;
        if (1-absCos>=epsilon) cerr = 1;
        if(cerr)printf("  ==> Convergence failure!\n");
    }

//    MatrixXf Ae = E*D2*W;
    ica = W.transpose()*Z;

//    cout << "ica:" << ica.transpose() << endl;
}

void kurtFpDeIcaf(const MatrixXf X,Ref<MatrixXf> ica,int &cerr){
    srand(1);
    int numVars = X.rows();
    int numSamples  = X.cols();
    int maxNumIter = 200;
    cerr = 0;
    MatrixXf Z = X;
    int numOfIC = numVars;
    float  epsilon= 0.0001;
#ifdef FecgICAmf_LOG_ON
    printf("FastIca, cosh , deflationary \n");
    printf("epsilon=%12.6f \n", epsilon);
#endif
    MatrixXf W(numVars,numVars);
    W.setZero(numVars,numVars);
    MatrixXf w(numVars,1);
#ifdef not_random_number
    //    MatrixXf ws(numVars,numVars);
    ////这里是为了保证和matlab每次随机生成的数相同，使得到的结果相同。matlab中每次用rand('state',0);重置了生成随机数状态。
    ////并且matlab生成随机数只取用了前16个，因此这里保留了要用的随机数，用于后续计算结果与matlab保持一致。
//    ws<<0.450129285147175,
//            -0.268861486425712,
//            0.106842583541787,
//            -0.0140175312907003,
//
//            0.391298966148902,
//            0.262096833027395,
//            -0.0435323348316586,
//            -0.481496356751776,
//
//            0.321407164295253,
//            -0.0552966356468058,
//            0.115432348100095,
//            0.291937037427035,
//
//            0.421812970744803,
//            0.238207245810665,
//            -0.323733855505382,
//            -0.0942937869379045;
#endif
    MatrixXf ZW3;
    for (int ic = 0; ic < numOfIC; ++ic) {
#ifdef FecgICAmf_LOG_ON
        printf("Component=%3d\n",ic);
#endif
        for (int j = 0; j < numVars; j++) {
            w(j,0) = static_cast<float>(rand()) / RAND_MAX - 0.5;
//#ifdef FecgICAmf_LOG_ON
//            cout<<"j is:"<<j<<endl;
//            cout<<"random w(j,0) is："<<w(j,0)<<endl;
//            cout<<"random w is："<<w<<endl;
//#endif
        }

//        w = ws.row(ic).transpose();
        w = w/w.norm();
        MatrixXf wOld(numVars,1);
        wOld.setZero(numVars,1);
        int iter = 0;
        float absCos;
        for ( ; iter < maxNumIter+1; ++iter) {
            MatrixXf absCos_Matrix = w.transpose()*wOld;
            absCos = absCos_Matrix(0);
            absCos = abs(absCos);
            if (1-absCos < epsilon)break;
            wOld = w;

            ZW3 = Z.transpose()*w;
            ZW3 = ZW3.array().cube();
            w = Z*ZW3/numSamples - 3*w;

            w = w - W*W.transpose()*w;
            w = w/w.norm();
        }
#ifdef FecgICAmf_LOG_ON
        printf("'numIt=%3d,%9.6f\n",iter+1, 1-absCos);
#endif
        W.col(ic)= w;
        if (1-absCos>=epsilon) cerr = 1;
        if(cerr)printf("  ==> Convergence failure!\n");
    }

//    MatrixXf Ae = E*D2*W;
    ica = W.transpose()*Z ;

}

MatrixXf FecgICAf(Ref<MatrixXf> X,int fs){
    if (X.rows()!=WINDOW_SIZE*INTER ){
        cout<<"FecgICAf error :input data size is wrong!"<<endl;
        cout<<"input data size is:("<<X.rows()<<","<<X.cols()<<")"<<endl;
        cout<<"(WINDOW_SIZE,CHANNELS) is:("<<WINDOW_SIZE*INTER<<","<<CHANNELS*(2*R_DELAY+1)<<")"<<endl;
        return X;
    }
    if(!X.any()){
        cout<<"FecgICAf error :input data is all 0!"<<endl;
        return X;
    }
    if(fs!=FS*INTER){
        cout<<"FecgICAf error :input fs*inter is not FS*inter!"<<endl;
        cout<<"input*inter fs is:"<<fs<<endl;
        cout<<"FS*inter is:"<<FS*INTER<<endl;
        return X;
    }

//    printf("\n --------------------------------------------------------- \n");
//    [progpath, progname] = fileparts(which(mfilename));
//    fprintf("Program: %s,  record name: %s\n", progname, cName);

    int ndt = X.rows();
    int ns  = X.cols();

    MatrixXf Se1(ns,ndt);

    float vtime[ndt];
    for (int i = 0; i < ndt; i++) {
        vtime[i] = float(i+1.0)/float(fs) ;
    }
    VectorXf col_mean = X.colwise().mean();
    VectorXf col_std(ns);
    Std_col(X,col_std);
    for (int i = 0; i < ns; ++i) {
        X.col(i).array() -= col_mean(i);
        X.col(i) =  X.col(i) /col_std(i);
    }
    int cer =0;
    coshFpDeIcaf(X.transpose(), Se1, cer);
    if (cer)kurtFpDeIcaf(X.transpose(), Se1, cer);
    return Se1.transpose();
}

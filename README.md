# ECG_mat2c
 ECG_mat2c program

2023/12/11 update 

新增降采样函数dcimate，插值函数interp，新增能返回滤波结束时滤波器状态的filter函数





2023/12/15 update

文件：
	algo_test_200hz_5000.txt  为母心胎心数据，
	algo_test_200hz_5000_emg.txt  为不包含母心胎心的200hz肌电数据
	ehgdata5k  为母心胎心数据，注意此数据为七通道，读取文件时需注意





update::

1. 修复了一些已经找到的问题
2. 新增离线的大部分函数，离线即将完成





2024/3/8 update
1. 删除ImpartCanc中低通滤波，直接使用中值滤波的结果
2. 删除主体框架中derivate差分滤波
3. 删除getspike函数中聚类函数
4. 删除fastica中自带的白化（待merge）
5. 对通道筛选改动，使用心电幅值和间隔方差/均值 做质量因子
6. 步长改动
7. 主体框架调整（待merge）
	
2024/3/8 update

完成
1.去掉了主要函数中算法冗余部分；
2.纠正了主要函数报错问题，并按照组会上提出方法改进框架。

待做：
1. 数据步进问题，现在是按照窗的起始点推进步长，按照实际情况来说，应该是窗的终止点推进步长；
2. 小函数中算法冗余部分未纠正，小算法中一些未用到的函数未注释；
3. 选通道问题暂未解决；
4. 在待做1.3.中涉及数据拼接问题还未勘正。

可尝试：
1. 离线中，ICA部分的标准化操作是否可以省略。
2. 离线中，getspike部分：
% 归一化
x_jd=x_jd/prctile(abs(x_jd),99);步骤是否可以省略

2024/3/11 update

1. 数据步进问题：按照实际情况，将按照窗的起始点推进步长更改为，按照窗的终止点推进步长；
2. 完善了相应的数据拼接问题。

可尝试：
1. 在主函数main中，///混合心电信号的窗长输出
    MatrixXf Semf = MatrixXf::Zero(WINDOW_SIZE,1);
    ///母亲心电信号的窗长输出
    MatrixXf Sem  = MatrixXf::Zero(WINDOW_SIZE,1);
    ///胎儿心电信号的窗长输出
    MatrixXf Sef  = MatrixXf::Zero(WINDOW_SIZE,1);
涉及在线心电输出时候，可以不输出全部，只输出需要的那部分。


2025/9/3 update

修改：
1.部分滤波参数和constant常数修改
2.DEBUG鲁棒性提升修改
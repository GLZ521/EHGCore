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
	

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





后续工作：
1. 由于在线部分已经完成，将继续使用各种数据测试在线部分。

2. 整合离线部分，debug离线部分

   

问题：
matlab中关于离线后续部分的算法有些问题，正在试图修改。
	





12/25 update

更新鲁棒性

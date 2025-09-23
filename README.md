# 宫缩

### preprocessUC

预处理函数，对固定通道进行滤波，信号为channel*n_samples, 实时运行，通道预先确定（暂时）

### extract_etoco

实时提取宫缩包络，输出1*win_len长度信号，画图用

需要buffer缓存最新步长数据

### UCDetection

实时处理结束后，离线处理缓存得到的宫缩包络信号，需要手动固定时间范围，比如20min-30min
输出分析结果，包括宫缩次数，平均宫缩持续时间，识别到的宫缩活动段，其中宫缩活动段的数据形式为02:30, 03:21，使用vector<vector<string>>存储，分别为起始时间与结束时间

### 在线逻辑

预先选择一个通道（暂时）

实时输入数据流，buffer长度（窗长）30s，步长（0.25s）

对窗长数据进行preprocessUC，extract_etoco处理，保存最新步长内的宫缩包络数据，对于第一个窗的数据直接全部保存

实时绘制extract_etoco输出的最新步长的宫缩包络曲线图

### 离线处理逻辑

对应最终报告单，可输出UCDetection的处理结果，处理结果在UCResult类中




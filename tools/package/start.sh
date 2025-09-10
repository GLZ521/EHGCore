#!/bin/bash

script_dir=$(cd "$(dirname "$0")"; pwd)

# 全局数组，存储所有可执行程序名称
executable_files=()

bin_name() {
    executable_files=()
    for file in $(find "$script_dir/bin" -type f); do
        if [ -x "$file" ]; then  # 判断是否具有可执行权限
            executable_files+=("$(basename "$file")")
        fi
    done
}

start() {
    bin_name  # 先获取可执行程序列表
    echo "start..."
    echo "CONFIG_FILE_PATH: $CONFIG_FILE_PATH"
    # 示例：启动所有可执行程序
    for file in "${executable_files[@]}"; do
        echo "启动: $file"
        # 实际启动命令，例如：
        echo "$script_dir/bin/$file"
        nohup setsid "$script_dir/bin/$file" > $file.log 2>&1 &
    done
}

restart() {
    echo "Restarting all services..."
    
    # 停止所有可执行程序
    stop

    # 等待进程完全退出
    sleep 2

    # 启动所有可执行程序
    start

    echo "Restart completed."
}

stop() {
    bin_name  # 先获取可执行程序列表
    echo "stop..."
    
    # 示例：停止所有可执行程序
    for file in "${executable_files[@]}"; do
        echo "停止: $file"
        # 实际停止命令，例如：
        # pkill -f "$file"
        ps -aux | grep $file | grep -v grep | awk '{print $2}' | xargs -r kill -9
    done
}

status() {
    bin_name  # 先获取可执行程序列表
    if [ ${#executable_files[@]} -eq 0 ]; then
        echo "未找到可执行程序"
        return
    fi

    # for file in "${executable_files[@]}"; do
    #     echo " - $file"
    # done

    # 检查进程是否运行（动态检查所有可执行程序）
    all_running=true
    for file in "${executable_files[@]}"; do
    
        if ! ps -aux | grep  "$file" | grep -v grep; then
            echo "进程 $file 未运行"
            all_running=false
        else
            echo "进程 $file 正在运行"
        fi
    done

    # if $all_running; then
    #     echo "所有进程正在运行"
    # else
    #     echo "部分进程未运行"
    # fi
}

# 主程序
case "$1" in
    start)
        start
        ;;
    stop)
        stop
        ;;
    status)
        status
        ;;
    restart)
        restart
        ;;
    *)
        echo "使用方法: $0 {start|stop|status|restart}"
        exit 1
        ;;
esac
//
// Created by JasonChen on 2024/3/14.
//

#ifndef ALGORITHM_BLOCKINGQUEUE_H
#define ALGORITHM_BLOCKINGQUEUE_H

#include <mutex>
#include <condition_variable>
#include <queue>
using namespace std ;
template<typename T>

class BlockingQueue{
private:
    queue<T> data ;
    mutex mtx ;
    condition_variable cv ;

public:
    BlockingQueue() = default ;
    void push(T v){
        lock_guard<mutex> lock(mtx);
        data.push(v) ;
        cv.notify_one() ;
    }

    T pop(){
        std::unique_lock<std::mutex> lock(mtx);
        while (data.empty()) {
            cv.wait(lock);
        }

        T value = data.front();
        data.pop();
        return value;
    }

    bool empty() {
        std::lock_guard<std::mutex> lock(mtx);
        return data.empty();
    }

    int size() {
        std::lock_guard<std::mutex> lock(mtx);
        return data.size();
    }
};

#endif //ALGORITHM_BLOCKINGQUEUE_H

/**
 * @file CircularBuffer.h
 * @brief Description
 * @author Jason Chen
 * @date 2025-10-21
 */

#ifndef CIRCULARBUFFER_H_
#define CIRCULARBUFFER_H_
#include <vector>
#include <mutex>
#include <optional>
#include <stdexcept>
#include <condition_variable>
#pragma once


namespace FlexMatrix::Earth::Core{

template<typename T>
class CircularBuffer {
public:
    CircularBuffer(size_t windowSize)
        : capacity_(windowSize * 2),
          windowSize_(windowSize),
          buffer_(windowSize * 2) {}

    // 禁用拷贝
    CircularBuffer(const CircularBuffer&) = delete;
    CircularBuffer& operator=(const CircularBuffer&) = delete;

    // 添加一个数据
    void Add(const T& row) {
        std::lock_guard<std::recursive_mutex> lock(mutex_);

        buffer_[writePos_] = row;
        writePos_ = (writePos_ + 1) % capacity_;

        notEmpty_.notify_one();
    }

    int Size() const {
        std::lock_guard<std::recursive_mutex> lock(mutex_);
        return (writePos_ - readPos_ + capacity_) % capacity_;
    }

    // 判断是否有足够数据可以组成一个滑窗
    bool IsReady() const {
        std::lock_guard<std::recursive_mutex> lock(mutex_);
        return Size() >= windowSize_;
    }

    // 获取滑窗数据（非阻塞）
    std::optional<std::vector<T>> GetWindow(const int &step) {
        std::lock_guard<std::recursive_mutex> lock(mutex_);
        if (Size() < windowSize_) return std::nullopt;

        std::vector<T> window(windowSize_);

        // 环形拷贝
        for (size_t i = 0; i < windowSize_; ++i) {
            size_t index = (readPos_ + i) % capacity_;
            window[i] = buffer_[index];
        }

        // 滑动 step
        readPos_ = (readPos_ + step) % capacity_;

        return window;
    }

    bool GetWindow(int step, std::vector<T> &outWindow) {
        std::lock_guard<std::recursive_mutex> lock(mutex_);
        if (Size() < windowSize_) return false;

        outWindow.resize(windowSize_);
        for (size_t i = 0; i < windowSize_; ++i) {
            size_t index = (readPos_ + i) % capacity_;
            outWindow[i] = buffer_[index];
        }

        readPos_ = (readPos_ + step) % capacity_;
        return true;
    }

    // 获取滑窗数据（阻塞直到准备好）
    std::vector<T> GetWindowBlocking(const int &step) {
        std::unique_lock<std::recursive_mutex> lock(mutex_);
        notEmpty_.wait(lock, [&]() { return Size() > windowSize_; });

        std::vector<std::vector<T>> window(windowSize_);
        for (size_t i = 0; i < windowSize_; ++i) {
            size_t index = (readPos_ + i) % capacity_;
            window[i] = buffer_[index];
        }

        readPos_ = (readPos_ + step) % capacity_;

        return window;
    }

    // 获取总容量
    size_t Capacity() const { return capacity_; }

    void Clear() {
        std::lock_guard<std::recursive_mutex> lock(mutex_);

        // 可选：清零数据，避免留下旧数据痕迹
        std::fill(buffer_.begin(), buffer_.end(), T());

        writePos_ = 0;
        readPos_ = 0;
    }

private:
    mutable std::recursive_mutex mutex_;
    std::condition_variable_any notEmpty_;

    std::vector<T> buffer_;
    size_t capacity_ = 0;
    size_t windowSize_ = 0;

    size_t writePos_ = 0;
    size_t readPos_ = 0;
};
}

#endif // CIRCULARBUFFER_H_
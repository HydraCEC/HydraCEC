// Bitset implementation

#ifndef BITSET_H_
#define BITSET_H_
#include <random>
#include <limits>
#include <queue>
#include <vector>
#include <atomic>
#include <iostream>
typedef unsigned long long ull;

class Bitset {
public: 
    static const ull size_correcter = 1ull;
    static const ull one_bit = 1ull;
    static const ull zero_bit = 0ull;
    int bits = 8 * sizeof(ull);
    int m_size = 0, n = 0;
    ull *array = nullptr, hashval;
    
    // 添加析构函数，确保内存自动释放
    ~Bitset() {
        if (array != nullptr) {
            ::free(array);
            array = nullptr;
        }
    }
    
    void print();
    void hash() noexcept;
    void allocate(int sz) noexcept;
    void random() noexcept;
    void free() noexcept;
    void eqs(const Bitset& u, int s) noexcept;
    void ands(const Bitset& u, const Bitset& v, int s, int s1, int s2) noexcept;
    void xors(const Bitset& u, const Bitset& v, int s, int s1, int s2) noexcept;

    bool operator==(const Bitset& rhs) const noexcept;

    constexpr int size() const noexcept;

    //******** Modifiers **********//
    void set() noexcept;
    Bitset& set(int);
    void reset() noexcept;
    Bitset& reset(int);
    Bitset& flip() noexcept;

    Bitset& operator=(const Bitset& other) noexcept;
    Bitset operator~() const noexcept;
    int operator[](int) noexcept;

    //********** Element access********//
    bool all() const noexcept;
};

class BitsetPool {
public:
    BitsetPool() = default;
    void expand(int n = 128);
    void init(int _w, int _n);
    ~BitsetPool();
    Bitset* allocate();
    void release(Bitset* p);
    void clear();

    int w = 0;
    int total_mem_mb = 0;

private:
    // 全局空闲队列：使用互斥锁保护；搭配线程局部缓存减少锁竞争
    std::queue<Bitset*> freeList;
    std::atomic_flag free_lock = ATOMIC_FLAG_INIT; // 轻量自旋锁

    // 线程局部缓存：批量从全局池获取，默认不强制回流
    static constexpr int kLocalBatchSize = 128;   // 一次批量获取数量
};

#endif
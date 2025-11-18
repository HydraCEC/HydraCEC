#include <cassert>
#include "bitset.h"
#include <immintrin.h>

// 每个线程独立的 RNG，避免竞争与数据竞争
static thread_local std::mt19937_64 tls_rng(1000007);
static thread_local std::uniform_int_distribution<unsigned long long> tls_distr;

#define ENABLE_AVX false

void Bitset::print() {
    for (int i = 0; i < m_size; i++) {
        for (int j = 0; j < bits; j++)
            printf("%d", (array[i] >> (bits - j - 1)) & 1);
    }
    puts("");
}

void Bitset::allocate(int sz) noexcept{
    n = sz;
    assert(n % bits == 0);
    m_size = n / bits;
    // 使用 posix_memalign 获取 64 字节对齐内存，无需 size 为对齐倍数
    void* ptr = nullptr;
    size_t bytes = sizeof(ull) * m_size;
    assert(posix_memalign(&ptr, 64, bytes) == 0);
    array = static_cast<ull*>(ptr);
}

void Bitset::random() noexcept{
    for (int i = 0; i < m_size; i++)
        array[i] = tls_distr(tls_rng);
}

void Bitset::hash() noexcept{
    hashval = array[0];
    for (int i = 1; i < m_size; i++)
        hashval += i * array[i];
}

void Bitset::free() noexcept{
    if (array != nullptr) {
        ::free(array);
        array = nullptr;
    }
}

void Bitset::eqs(const Bitset& u, int s) noexcept{
    if (s > 0) {
        for (int i = 0; i < m_size; i++)
            array[i] = u.array[i];
    }
    else {
        for (int i = 0; i < m_size; i++)
            array[i] = ~u.array[i];
    }
}


void Bitset::ands(const Bitset& u, const Bitset& v, int s, int s1, int s2) noexcept{
#if ENABLE_AVX
    __m256i a, b, c;
    for (int i = 0; i < m_size; i+=4) {
        a = _mm256_load_si256((__m256i*)&u.array[i]);
        b = _mm256_load_si256((__m256i*)&v.array[i]);

        if (s1 < 0) a = ~a;
        if (s2 < 0) b = ~b;

        c = _mm256_and_si256(a, b);
        _mm256_store_si256((__m256i*)&array[i], c);
    }
#else
    if (s1 > 0) {
        for (int i = 0; i < m_size; i++)
            array[i] = u.array[i];
    }
    else {
        for (int i = 0; i < m_size; i++) {
            array[i] = ~(u.array[i]);
        }
    }    
    if (s2 > 0) {
        for (int i = 0; i < m_size; i++)
            array[i] &= v.array[i];
    }
    else {
        for (int i = 0; i < m_size; i++)
            array[i] &= ~(v.array[i]);
    }
    if (s < 0) {
        for (int i = 0; i < m_size; i++)
            array[i] = ~array[i];
    }
#endif
}

void Bitset::xors(const Bitset& u, const Bitset& v, int s, int s1, int s2) noexcept{
#if ENABLE_AVX
    __m256i a, b, c;
    for (int i = 0; i < m_size; i+=4) {
        a = _mm256_load_si256((__m256i*)&u.array[i]);
        b = _mm256_load_si256((__m256i*)&v.array[i]);

        if (s1 < 0) a = ~a;
        if (s2 < 0) b = ~b;

        c = _mm256_xor_si256(a, b);
        _mm256_store_si256((__m256i*)&array[i], c);
    }
#else
    if (s1 > 0) {
        for (int i = 0; i < m_size; i++)
            array[i] = u.array[i];
    }
    else {
        for (int i = 0; i < m_size; i++)
            array[i] = ~(u.array[i]);
    }
    if (s2 > 0) {
        for (int i = 0; i < m_size; i++)
            array[i] ^= v.array[i];
    }
    else {
        for (int i = 0; i < m_size; i++)
            array[i] ^= ~(v.array[i]);
    }
    if (s < 0) {
        for (int i = 0; i < m_size; i++)
            array[i] = ~array[i];
    }
#endif
}

bool Bitset::operator==(const Bitset& rhs) const noexcept {
    assert(m_size == rhs.m_size);
    for (int i = 0; i < m_size; i++)
    {
        if (array[i] != rhs.array[i]) { return false; }
    }
    return true;
}

constexpr int Bitset::size() const noexcept {
    return n;
}

void Bitset::set() noexcept {
    for (int i = 0; i < m_size; i++)
    {
        array[i] |= ~zero_bit;
    }    
}

int Bitset::operator[](int position) noexcept {
    int index = position / bits;
    int pos = position - index * bits;
    return (array[index] & ( one_bit << pos )) != 0;
}

Bitset& Bitset::set(int position) {
    int index = position / bits;
    int pos = position - index * bits;
    array[index] |= ( one_bit << pos );
    return *this;
}


void Bitset::reset() noexcept {
    for (int i = 0; i < m_size; i++)
    {
        array[i] &= zero_bit;
    }
}


Bitset& Bitset::reset(int position) {
    int index = position / bits;
    int pos = position - index * bits;
    array[index] &= ~( one_bit << pos );
    return *this;
}

Bitset& Bitset::flip() noexcept {    
    for (int i = 0; i < m_size; i++)
    {
        array[i] = ~(array[i]);
    }
    return *this;
}

Bitset& Bitset::operator=(const Bitset& other) noexcept {
    assert(n == other.n);
    for (int i = 0; i < m_size; i++)
    {
        array[i] = other.array[i];
    }
    return *this;
}

Bitset Bitset::operator~() const noexcept {
    Bitset tmp;
    tmp.allocate(n);
    for (int i = 0; i < m_size; i++)
    {
        tmp.array[i] = ~array[i];
    }
    return tmp;
}

// **********Element access********* //



// bool Bitset::all() const noexcept {
//     for (int i = 0; i < n; i++)
//     {
//         if (this->operator[](i) != one_bit) { return false; }
//     }    
//     return true;
// }


void BitsetPool::expand(int n) {
    while (free_lock.test_and_set(std::memory_order_acquire)) {}
    for (int i = 0; i < n; i++) {
        Bitset* p = new Bitset();
        p->allocate(w);
        freeList.push(p);
    }
    total_mem_mb += n * (w / 1024 / 1024 / 8);
    free_lock.clear(std::memory_order_release);
}

void BitsetPool::init(int _w, int _n) {
    w = _w;
    expand(_n);
}

BitsetPool::~BitsetPool() {
    clear();
    while (free_lock.test_and_set(std::memory_order_acquire)) {}
    while (!freeList.empty()) {
        auto p = freeList.front();
        freeList.pop();
        p->free();
        delete p;
    }
    free_lock.clear(std::memory_order_release);
}

Bitset* BitsetPool::allocate() {
    struct LocalCache { std::vector<Bitset*> buf; };
    thread_local LocalCache cache;

    if (!cache.buf.empty()) {
        Bitset* p = cache.buf.back();
        cache.buf.pop_back();
        return p;
    }

    while (cache.buf.empty()) {
        while (free_lock.test_and_set(std::memory_order_acquire)) {}
        if ((int)freeList.size() >= kLocalBatchSize) {
            for (int i = 0; i < kLocalBatchSize && !freeList.empty(); i++) {
                cache.buf.push_back(freeList.front());
                freeList.pop();
            }
            free_lock.clear(std::memory_order_release);
            break;
        }
        free_lock.clear(std::memory_order_release);
        int need = std::max(kLocalBatchSize * 2, 256);
        expand(need);
    }

    Bitset* res = nullptr;
    if (!cache.buf.empty()) {
        res = cache.buf.back();
        cache.buf.pop_back();
    }

    return res;
}

void BitsetPool::release(Bitset* p) {
    if (p == nullptr) return;
    struct LocalCache { std::vector<Bitset*> buf; };
    thread_local LocalCache cache;
    cache.buf.push_back(p);
}

void BitsetPool::clear() {
}
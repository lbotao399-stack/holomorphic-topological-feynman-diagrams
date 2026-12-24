// Common exact modular rank computation for the two marked complexes.
#pragma once
#ifdef NDEBUG
#error Assertions are required
#endif
#include <algorithm>
#include <array>
#include <bit>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <memory>
#include <unordered_map>
#include <vector>
using namespace std;
constexpr int p = 251;
int inv[p];
using Word = array<int, 6>;
using Entry = pair<int, int>;
using Col = vector<Entry>;
uint64_t key(Word w, int n) {
  assert(n <= 5); // Keys index the middle and lower rows only.
  uint64_t h = 0;
  for (int i = 0; i < n; i++) {
    assert(0 <= w[i] && w[i] < 2048);
    h = (h << 11) | w[i];
  }
  return h;
}
// Sparse elimination over F_251. A nonzero packed entry stores index and
// residue. The two bitsets visit just the potentially nonzero rows.
struct Rank {
  vector<vector<unsigned>> piv;
  vector<long long> val;
  vector<uint64_t> bits, high;

  int top = -1, count = 0;
  Rank(int n) : piv(n), val(n), bits((n + 63) / 64), high((n + 4095) / 4096) {}
  inline void put(int i, int v) {
    int j = i >> 6;
    high[j >> 6] |= 1ULL << (j & 63);
    bits[j] |= 1ULL << (i & 63);
    top = max(top, j >> 6);
    val[i] += v;
  }
  int pop() {
    while (top >= 0 && high[top] == 0)
      --top;
    if (top < 0)
      return -1;
    int j = (top << 6) + 63 - countl_zero(high[top]);
    int x = 63 - countl_zero(bits[j]);
    bits[j] ^= 1ULL << x;
    if (!bits[j])
      high[top] ^= 1ULL << (j & 63);
    return (j << 6) + x;
  }
  void add(const Col &v) {
    for (auto [i, c] : v)
      put(i, c);
    while (true) {
      int j = pop();
      if (j < 0)
        return;
      int h = val[j] % p;
      val[j] = 0;
      if (!h)
        continue;
      if (h < 0)
        h += p;
      if (piv[j].empty()) {
        auto &x = piv[j];
        ++count;
        while (true) {
          int i = pop();
          if (i < 0)
            break;
          int g = val[i] % p;
          val[i] = 0;
          if (g) {
            if (g < 0)
              g += p;
            x.push_back((i << 8) | (g * inv[h] % p));
          }
        }
        if (x.empty())
          x.push_back(0);
        return;
      }
      for (unsigned x : piv[j])
        if (x)
          put(x >> 8, -h * int(x & 255));
    }
  }
};

// When few pivots are missing, compute the remaining quotient once.
// Each basis coordinate maps to its nonpivot coordinates there.
struct Remaining {
  int k;
  Rank rank;
  vector<int> image;
  Remaining(const Rank &b, const vector<char> &deleted, int k)
      : k(k), rank(k), image(k * deleted.size()) {
    int id = 0;
    for (int j = 0; j < int(deleted.size()); j++) {
      if (deleted[j])
        continue;
      int *dst = &image[j * k];
      if (b.piv[j].empty()) {
        assert(id < k);
        dst[id++] = 1;
        continue;
      }
      int batch = 0;
      for (unsigned x : b.piv[j])
        if (x) {
          const int *src = &image[int(x >> 8) * k];
          int factor = p - int(x & 255);
          for (int i = 0; i < k; ++i)
            dst[i] += src[i] * factor;
          if (++batch == 30000) {
            for (int i = 0; i < k; ++i)
              dst[i] %= p;
            batch = 0;
          }
        }
      for (int i = 0; i < k; ++i)
        dst[i] %= p;
    }
    assert(id == k);
  }
  void add(const Col &v) {
    vector<int> col(k);
    for (auto [j, c] : v)
      for (int i = 0; i < k; i++)
        col[i] += c * image[j * k + i];
    Col w;
    for (int i = 0; i < k; i++)
      if (col[i] % p)
        w.emplace_back(i, col[i] % p);
    rank.add(w);
  }
};
template<class Basis, class Setup>
array<int,3> ranks(Setup s, bool require_zero = true) {
  Basis lo(s, s.n - 1), mid(s, s.n), low2(s, s.n - 2);
  int nb = mid.arr.size();
  assert(nb < (1 << 22));
  Rank a(lo.arr.size()), b(nb), prev(low2.arr.size());
  Col y;
  vector<char> deleted(nb);
  for (auto w : lo.arr) {
    low2.boundary(w, y);
    prev.add(y);
  }
  int rmax = lo.arr.size() - prev.count;
  for (int j = 0; j < nb && a.count < rmax; j++) {
    int old = a.count;
    lo.boundary(mid.arr[j], y);
    a.add(y);
    deleted[j] = (a.count > old);
  }
  // Project away the selected independent columns of the previous
  // boundary. Projection is injective on cycles by zero composition.
  vector<Col> box[22];
  s.words(s.n + 1, [&](const auto &w) {
    mid.boundary(w, y);
    erase_if(y, [&](auto e) { return deleted[e.first]; });
    assert(y.size() < 22);
    if (!y.empty())
      box[y.size()].push_back(y);
  });
  int target = nb - a.count;
  unique_ptr<Remaining> small;
  for (auto &stack : box) {
    for (auto &v : stack) {
      if (b.count + (small ? small->rank.count : 0) >= target)
        break;
      if (!small && nb - a.count - b.count <= 96)
        small = make_unique<Remaining>(b, deleted, nb - a.count - b.count);
      if (small)
        small->add(v);
      else
        b.add(v);
    }
  }
  int r = b.count + (small ? small->rank.count : 0);

  assert(!require_zero || nb == a.count + r);
  return {nb,a.count,r};
}

void init_inv() {
  inv[1] = 1;
  for (int i = 2; i < p; ++i)
    inv[i] = p - p / i * inv[p % i] % p;
}

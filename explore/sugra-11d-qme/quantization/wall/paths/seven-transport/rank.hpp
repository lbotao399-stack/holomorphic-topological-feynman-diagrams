// Sparse elimination for rank lower bounds. Use cap=n for exact elimination.
#pragma once
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <utility>
#include <vector>
using namespace std;
#ifndef PRIME
#define PRIME 1009
#endif
constexpr int P = PRIME;
static_assert(P == 1009 || P == 1013);
#ifdef NDEBUG
#error Enable assertions
#endif
int mod(int64_t v) {
  v %= P;
  return v < 0 ? v + P : v;
}
int inv[P];
using Row = vector<pair<int, int>>;
struct Sparse {
  int n, rank, cap;
  vector<Row> A;
  vector<int> u;
  Sparse(int n, int cap) : n(n), rank(0), cap(cap), A(n), u(n) {}
  void compact(Row &r) {
    for (auto [j, v] : r)
      u[j] = mod(u[j] + v);
    int k = 0;
    for (auto [j, v] : r)
      if (u[j]) {
        r[k++] = {j, u[j]};
        u[j] = 0;
      }
    r.resize(k);
    sort(r.begin(), r.end());
  }
  void add(Row r) {
    compact(r);
    static Row buf;
    int steps = 0;
    while (!r.empty()) {
      if ((int)r.size() > cap || ++steps > n)
        return;
      auto &a = A[r[0].first];
      if (a.empty() || (cap < n && a.size() > r.size())) {
        rank += a.empty();
        int z = inv[r[0].second];
        for (auto &p : r)
          p.second = p.second * z % P;
        r.swap(a);
        if (r.empty())
          return;
      }
      int z = P - r[0].second;
      buf.clear();
      for (size_t i = 1, j = 1; i < r.size() || j < a.size();) {
        if (j == a.size() || (i < r.size() && r[i].first < a[j].first)) {
          buf.push_back(r[i++]);
          continue;
        }
        int k = a[j].first, c = z * a[j++].second;
        if (i < r.size() && r[i].first == k)
          c += r[i++].second;
        if (c % P)
          buf.push_back({k, c % P});
      }
      r.swap(buf);
    }
  }
};

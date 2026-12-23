#pragma once
#include <algorithm>
#include <array>
#include <cassert>
#include <map>
#include <iostream>
#include <cmath>
#include <vector>
#include <queue>
#include <stdexcept>
#include <unordered_map>
#include <string>
#include <tuple>
#include <numeric>
#include <set>
#include <cstdint>
using namespace std;
constexpr int P = 251;
#define check(x)                                                                               \
  do {                                                                                         \
    if (!(x))                                                                                  \
      throw runtime_error(string("check failed ") + #x + " at " + to_string(__LINE__));        \
  } while (false)
int md(int64_t x) { return (x % P + P) % P; }
int inv(int x) {
  int y = 1;
  check(x);
  for (int p = P - 2; p; p /= 2, x = md(x * x))
    if (p % 2)
      y = md(x * y);
  return y;
}
using V = vector<int>;
using Col = vector<pair<int, int>>;
using Mat = vector<Col>;
void combine(Col &c) {
  sort(c.begin(), c.end());
  int t = 0;
  for (int i = 0; i < (int)c.size();) {
    int j = i + 1, v = c[i].second;
    while (j < (int)c.size() && c[j].first == c[i].first)
      v += c[j++].second;
    if (md(v))
      c[t++] = {c[i].first, md(v)};
    i = j;
  }
  c.resize(t);
}
Mat transpose(Mat const &A, int n) {
  Mat B(n);
  for (int j = 0; j < (int)A.size(); j++)
    for (auto [i, v] : A[j])
      B[i].push_back({j, v});
  return B;
}
void product(Mat const &A, Mat const &B, int k) {
  V touched, acc(k);
  for (auto const &col : A) {
    for (auto [j, v] : col)
      for (auto [i, c] : B[j]) {
        if (!acc[i])
          touched.push_back(i);
        acc[i] = md(acc[i] + v * c);
      }
    for (int i : touched)
      check(!acc[i]);
    touched.clear();
  }
}
struct Pivot {
  int i, j;
  Col col;
};
struct Solve {
  Mat links;
  vector<Pivot> history;
  void add(int j, int t, int n) { links[j].emplace_back(t, n); }
};
struct Sparse {
  Mat col;
  vector<V> row;
  V degree;
  vector<V> cq, rq;
  int rank = 0, nq = 0;
  int64_t cost = 0, fill = 0;
  int lr = 0, lc = 0;
  Sparse(Mat &cs, V const &used) : col(std::move(cs)), row(used.size()), degree(used.size()) {
    for (int j = 0; j < (int)col.size(); j++) {
      Col &c = col[j];
      c.erase(remove_if(c.begin(), c.end(), [&](auto p) { return used[p.first]; }), c.end());
      for (auto [i, v] : c) {
        degree[i]++;
        row[i].push_back(j);
      }
      queueC(j);
    }
    for (int i = 0; i < (int)row.size(); i++)
      queueR(i);
  }
  void queueR(int i) {
    int k = degree[i];
    if (!k)
      return;
    if (k >= (int)rq.size())
      rq.resize(k + 1);
    nq++;
    rq[k].push_back(i);
    lr = min(lr, k);
  }
  void queueC(int j) {
    int k = col[j].size();
    if (!k)
      return;
    if (k >= (int)cq.size())
      cq.resize(k + 1);
    nq++;
    cq[k].push_back(j);
    lc = min(lc, k);
  }
  void clear() {
    while (lr < (int)rq.size()) {
      auto &v = rq[lr];
      while (!v.empty() && degree[v.back()] != lr)
        v.pop_back();
      if (!v.empty())
        break;
      lr++;
    }
    while (lc < (int)cq.size()) {
      auto &v = cq[lc];
      while (!v.empty() && (int)col[v.back()].size() != lc)
        v.pop_back();
      if (!v.empty())
        break;
      lc++;
    }
  }
  int get(int i, int j) {
    auto &c = col[j];
    auto it = lower_bound(c.begin(), c.end(), make_pair(i, -1));
    return it == c.end() || it->first != i ? 0 : it->second;
  }
  void cleanR(int i) {
    auto &r = row[i];
    sort(r.begin(), r.end());
    r.erase(unique(r.begin(), r.end()), r.end());
    r.erase(remove_if(r.begin(), r.end(), [&](int j) { return !get(i, j); }), r.end());
    check((int)r.size() == degree[i]);
  }
  int pi = -1, pj = -1;
  int64_t best = 0;
  void remove_row(int i) {
    if (!degree[i])
      return;
    cleanR(i);
    for (int j : row[i]) {
      auto &c = col[j];
      auto it = lower_bound(c.begin(), c.end(), make_pair(i, -1));
      check(it != c.end() && it->first == i);
      c.erase(it);
      queueC(j);
    }
    degree[i] = 0;
    V().swap(row[i]);
  }
  int64_t choice() {
    if (nq >= 1000000) {
      nq = 0;
      lr = lc = 0;
      vector<V>().swap(rq);
      vector<V>().swap(cq);
      for (int i = 0; i < (int)degree.size(); i++)
        queueR(i);
      for (int j = 0; j < (int)col.size(); j++)
        queueC(j);
    }
    clear();
    best = INT64_MAX;
    pi = pj = -1;
    if (lc >= (int)cq.size()) {
      check(lr >= (int)rq.size());
      return best;
    }
    auto consider = [&](int i, int j) {
      auto z = 1LL * (degree[i] - 1) * (col[j].size() - 1);
      if ((int64_t)z < best) {
        best = z;
        pi = i;
        pj = j;
      }
    };
    if (lc <= lr || lr > 1) {
      int count = 0;
      for (auto it = cq[lc].rbegin(); it != cq[lc].rend() && count < 10; it++) {
        if ((int)col[*it].size() != lc)
          continue;
        for (auto [i, v] : col[*it])
          consider(i, *it);
        count++;
        if (!best)
          break;
      }
    }
    if (best > 0 && (lr <= lc + 2 || lc > 1)) {
      int count = 0;
      for (auto it = rq[lr].rbegin(); it != rq[lr].rend() && count < 4; it++) {
        if (degree[*it] != lr)
          continue;
        cleanR(*it);
        for (int j : row[*it])
          consider(*it, j);
        count++;
        if (!best)
          break;
      }
    }
    return best;
  }
  void step(V &used, Solve *sv) {
    Col tmp;
    check(pi >= 0 && !used[pi]);
    cleanR(pi);
    int mult = inv(get(pi, pj));
    auto &pc = col[pj];
    cost += best;
    rank++;
    used[pi] = 1;

    check(cost < 900000000LL);
    for (int j : row[pi]) {
      if (j == pj)
        continue;
      auto &c = col[j];
      int k = md(-get(pi, j) * mult);
      if (sv)
        sv->add(j, pj, k);
      tmp.clear();
      auto a = c.begin();
      for (auto [i, v] : pc) {
        while (a != c.end() && a->first < i)
          tmp.push_back(*a++);
        if (a != c.end() && a->first == i) {
          int u = md(a->second + k * v);
          if (u)
            tmp.emplace_back(i, u);
          else
            degree[i]--;
          ++a;
        } else {
          row[i].push_back(j);
          degree[i]++;
          fill++;
          tmp.emplace_back(i, md(k * v));
        }
      }
      tmp.insert(tmp.end(), a, c.end());
      c.swap(tmp);
      queueC(j);
    }
    Col old = std::move(pc);
    pc.clear();
    for (auto [i, v] : old) {
      degree[i]--;
      queueR(i);
      if (row[i].size() > size_t(degree[i]) * 3 + 40)
        cleanR(i);
    }
    check(degree[pi] == 0);
    if (sv)
      sv->history.push_back({pi, pj, std::move(old)});
    V().swap(row[pi]);
    pc.clear();
  }
  void stats() {
    int N = 0, M = 0;
    long long nz = 0;
    for (int d : degree)
      N += d > 0;
    for (auto const &c : col) {
      M += !c.empty();
      nz += c.size();
    }
    cerr << "[core " << N << " x " << M << " " << nz << "] (" << rank << " " << cost << ") ";
  }
};

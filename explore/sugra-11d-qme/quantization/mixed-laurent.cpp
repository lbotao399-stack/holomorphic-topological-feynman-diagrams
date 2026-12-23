#include <algorithm>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <utility>
#include <vector>

using namespace std;
constexpr int prime = 1009;
void check(bool good) {
  if (!good)
    throw runtime_error("Laurent rank check");
}
int getint() {
  unsigned char buf[4];
  cin.read(reinterpret_cast<char *>(buf), 4);
  check(bool(cin));
  return int(buf[0]) + int(buf[1]) * 256 + int(buf[2]) * 65536 +
         int(buf[3]) * 16777216;
}
int inverse(int v) {
  v %= prime;
  check(v != 0);
  int a = 1;
  for (int e = prime - 2; e; e /= 2) {
    if (e % 2)
      a = a * v % prime;
    v = v * v % prime;
  }
  return a;
}
using Vec = vector<int>;
using Entry = pair<int, int>;
using Sparse = vector<Entry>;
using Columns = vector<Sparse>;
using Small = uint16_t;
struct Matrix {
  int n = 0, m = 0;
  vector<Small> data;
  Matrix(int n0, int m0) : n(n0), m(m0), data(size_t(n0) * m0) {}
  Small *operator[](int i) { return data.data() + size_t(i) * m; }
};

struct Level {
  int pole, start, free, piv;
  Columns input, correction;
  static Columns read(int n) {
    Columns cols(n);
    for (auto &col : cols) {
      col.resize(getint());
      for (auto &[i, v] : col) {
        i = getint();
        v = getint();
        check(v > 0 && v < prime);
      }
    }
    return cols;
  }
  Level(int p, int cut, Vec &order) : pole(p), start(order.size()) {
    input = read(getint());
    free = getint();
    piv = getint();
    for (int i = 0; i < free + piv; ++i)
      order.push_back(getint());
    if (p > cut)
      correction = read(piv);
  }
  void remap(const Vec &index) {
    for (auto container : {&input, &correction}) {
      for (auto &col : *container) {
        for (auto &[r, v] : col) {
          r = index.at(r) - start;
          check(r >= (container == &input ? 0 : free + piv));
        }
      }
    }
  }
  Matrix kernel(Matrix &prev) {
    int nx = input.size(), width = nx + prev.m;
    Vec sequence(width);
    iota(sequence.begin(), sequence.end(), 0);
    stable_sort(sequence.begin(), sequence.begin() + nx, [&](int i, int j) {
      return input[i].size() < input[j].size();
    });
    vector<uint64_t> v(free + width);
    Columns pivot(free), basis;
    for (int i : sequence) {
      fill(v.begin(), v.end(), 0);
      v[free + i] = 1;
      if (i < nx) {
        for (auto [r, a] : input[i])
          if (r < free)
            v[r] += a;
      } else {
        for (int j = 0; j < free; ++j)
          v[j] = prev[j][i - nx];
      }
      int j = 0;
      for (; j < free; ++j) {
        int a = v[j] % prime;
        if (!a)
          continue;
        if (pivot[j].empty()) {
          int scale = inverse(a);
          for (int k = j + 1; k < free + width; ++k)
            if (int value = (v[k] % prime) * scale % prime)
              pivot[j].emplace_back(k, value);
          check(!pivot[j].empty());
          break;
        }
        for (auto [k, b] : pivot[j])
          v[k] += (prime - a) * b;
      }
      if (j == free) {
        basis.emplace_back();
        for (int k = 0; k < width; ++k)
          if (int value = v[free + k] % prime)
            basis.back().emplace_back(k, value);
      }
    }
    Matrix K(width, basis.size());
    for (int j = 0; j < K.m; ++j)
      for (auto [i, v] : basis[j])
        K[i][j] = v;
    return K;
  }

  Matrix lower(Matrix &prev, Matrix &K) {
    int nx = input.size();
    int remain = prev.n - free - piv;
    Matrix out(remain, K.m);
    if (!K.m)
      return out;
    Matrix elim(piv, K.m);
    int scale = inverse(7 * (pole - 1));
    Columns active(prev.n - free);
    for (int i = 0; i < nx; ++i)
      for (auto [r, a] : input[i])
        if (r >= free)
          active[r - free].emplace_back(i, a);
    for (int i = 0; i < piv; ++i)
      for (auto [r, a] : correction[i])
        active[r - free].emplace_back(nx + i, a);
    vector<uint32_t> acc(K.m);
    for (int row = free; row < prev.n; ++row) {
      fill(acc.begin(), acc.end(), 0);
      int count = 0;
      auto add = [&](const Small *source, int coeff) {
        if (!coeff)
          return;
        if (count++ == 3072) {
          for (auto &v : acc)
            v %= prime;
          count = 1;
        }
        for (int t = 0; t < K.m; ++t)
          acc[t] += source[t] * coeff;
      };
      for (int i = 0; i < prev.m; ++i)
        add(K[nx + i], prev[row][i]);
      for (auto [i, a] : active[row - free])
        add(i < nx ? K[i] : elim[i - nx], a);
      if (row < free + piv) {
        Small *dst = elim[row - free];
        for (int j = 0; j < K.m; ++j)
          dst[j] = (acc[j] % prime) * scale % prime;
      } else {
        Small *dst = out[row - free - piv];
        for (int j = 0; j < K.m; ++j)
          dst[j] = acc[j] % prime;
      }
    }
    return out;
  }
};
int main() {
  ios::sync_with_stdio(false);
  cin.tie(nullptr);
  check(getint() == prime);
  int T = getint(), h = getint(), hi = getint(), cut = getint();
  vector<Level> all;
  Vec order;
  for (int p = hi; p >= cut; --p)
    all.emplace_back(p, cut, order);
  check(cin.peek() == EOF);
  Vec index(order.size(), -1);
  for (int i = 0; i < int(order.size()); ++i) {
    check(index.at(order[i]) == -1);
    index[order[i]] = i;
  }
  Matrix prev(order.size(), 0);
  int total = 0;
  cout << "T " << T << " h " << h << " cutoff " << cut << " rows "
       << order.size() << endl;
  for (auto &step : all) {
    step.remap(index);
    Matrix K = step.kernel(prev);
    total += step.input.size();
    cout << step.pole << " " << step.input.size() << " " << prev.m << " "
         << step.free << " " << step.piv << " " << K.m << endl;
    if (step.pole > cut)
      prev = step.lower(prev, K);
    else
      cout << "total " << total << " dimension bound " << K.m << endl;
    step.input.clear();
    step.correction.clear();
  }
}

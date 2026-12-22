#pragma once
#include <algorithm>
#include <array>
#include <cstdlib>
#include <iterator>
#include <utility>
#include <cassert>
#include <fstream>
#include <iostream>
#include <map>
#include <numeric>
#include <string>
#include <unordered_map>
#include <vector>
#ifdef NDEBUG
#error assertions required
#endif
#include <cstdint>
using namespace std;
constexpr int prime = 1009;
int mod(long long a) {
  int v = a % prime;
  return v < 0 ? v + prime : v;
}
int inv(int a) {
  int z = 1;
  for (int i = prime - 2; i; i /= 2, a = mod(a * a))
    if (i & 1)
      z = mod(z * a);
  return z;
}
int dig(char a) { return a < 'a' ? a - 48 : a - 87; }
char cod(int i) { return i < 10 ? i + 48 : i + 87; }
using U = uint64_t;
U mix(U x) {
  x ^= x >> 29;
  x *= 0xbf58476d1ce4e5b9ULL;
  x ^= x >> 31;
  x *= 0x94d049bb133111ebULL;
  x ^= x >> 29;
  return x;
}
struct Rnd {
  U v;
  Rnd(U v) : v(v) {}
  U rand(int p = prime) { return mix(++v) % p; }
  template <typename T> void shuf(T &a) {
    for (int j = a.size(); j > 1; --j)
      swap(a[j - 1], a[rand(j)]);
  }
};
constexpr int D = 9;
using Mat = array<array<int, 9>, 9>;
Mat element(int i, int k) {
  Mat A{};
  Rnd rnd(1000000ULL * i + 10000 * k + 156378);
  int sum = 0;
  for (int j = 0; j < 8; j++) {
    A[j][j] = rnd.rand();
    sum += A[j][j];
  }
  A[8][8] = mod(-sum);
  if (k >= 2) {
    vector<int> z{0, 1, 2, 3, 4, 5, 6, 7, 8};
    rnd.shuf(z);
    for (int j = 0; j < 9; j++) {
      int s = z[j], t = z[(j + 1) % 9];
      A[s][t] = rnd.rand();
      if (j < 5)
        A[t][s] = rnd.rand();
      if (j < 8) {
        int t = z[(j + 2 + rnd.rand(6)) % 9];
        A[s][t] = rnd.rand();
      }
    }
  }
  return A;
}
template <int N> struct Sparse {
  array<int, N> diag{};
  vector<array<int, 3>> off;
  void assign(int i, int j, int val) {
    if (!val)
      return;
    if (i == j)
      diag[i] = mod(diag[i] + val);
    else
      off.push_back({i, j, mod(val)});
  }
  void make(const Mat &A) {
    if (N == 81) {
      for (int i = 0; i < 9; i++)
        for (int j = 0; j < 9; j++)
          if (A[i][j])
            for (int k = 0; k < 9; k++) {
              assign(9 * i + k, 9 * j + k, A[i][j]);
              assign(9 * k + j, 9 * k + i, -A[i][j]);
            }
    } else {
      int look[9][9][9]{};
      int l = 0;
      for (int i = 0; i < 9; i++)
        for (int j = i + 1; j < 9; j++)
          for (int k = j + 1; k < 9; k++)
            look[i][j][k] = l++;
      assert(l == 84);
      for (int i = 0; i < 9; i++)
        for (int j = i + 1; j < 9; j++)
          for (int k = j + 1; k < 9; k++)
            for (int z = 0; z < 3; z++) {
              int w[3] = {i, j, k};
              int v = w[z];
              for (int t = 0; t < 9; t++)
                if (A[t][v]) {
                  w[z] = t;
                  int a = w[0], b = w[1], c = w[2], s = 1;
                  if (a == b || b == c || a == c)
                    continue;
                  if (a > b) {
                    swap(a, b);
                    s = -s;
                  }
                  if (b > c) {
                    swap(b, c);
                    s = -s;
                  }
                  if (a > b) {
                    swap(a, b);
                    s = -s;
                  }
                  assign(look[a][b][c], look[i][j][k], s * A[t][v]);
                }
            }
    }
  }
};
U reverseword(U a) {
  U t = 0;
  while (a) {
    t = t * 8 + (a & 7);
    a >>= 3;
  }
  return t;
}
int len(U w) { return (66 - __builtin_clzll(w)) / 3; }
pair<U, int> canon(U w) {
  int n = len(w);
  U r = reverseword(w), a = w, b = r;
  for (int j = 1; j < n; j++) {
    w = (w >> 3) | ((w & 7) << (3 * n - 3));
    a = min(a, w);
    r = (r >> 3) | ((r & 7) << (3 * n - 3));
    b = min(b, r);
  }
  if (a == b && n % 2)
    return {0, 0};
  return {min(a, b), (a > b && n % 2) ? -1 : 1};
}
struct Half {
  int pre, letter;
};
using Grad = array<int, 81>;
int inner(const Grad &a, const Grad &b) {
  int x = 0, y = 0;
  long long z = 0;
  for (int i = 0; i < 9; i++) {
    x += a[10 * i];
    y += b[10 * i];
    for (int j = 0; j < 9; j++)
      z += a[9 * i + j] * b[9 * j + i];
  }
  return mod(z - 1LL * x * y * inv(9));
}
struct EvalPlan {
  vector<U> grads;
  vector<array<int, 2>> gradidx;
  unordered_map<U, int> gradid;
  int grad(U w) {
    auto [it, fresh] = gradid.emplace(w, grads.size());
    if (fresh)
      grads.push_back(w);
    return it->second;
  }

  int nlab = 0;
  vector<U> words;
  unordered_map<U, int> ix;
  vector<Half> halves;
  unordered_map<U, int> hid;
  vector<array<int, 4>> indices;
  EvalPlan() {
    hid[0] = 0;
    halves.push_back({-1, -1});
  }
  int add(U w) {
    auto t = ix.emplace(w, words.size());
    if (t.second)
      words.push_back(w);
    return t.first->second;
  }
  int half(U w) {
    auto it = hid.find(w);
    if (it != hid.end())
      return it->second;
    int p = half(w >> 3);
    nlab = max(nlab, int(w & 7));
    int z = halves.size();
    hid[w] = z;
    halves.push_back({p, int(w & 7)});
    return z;
  }
  void prepare() {
    for (U w : grads)
      gradidx.push_back({half(w), half(reverseword(w))});
    for (U w : words) {
      int ln = len(w);
      auto count = [](U w) {
        int r = 0;
        for (; w; w >>= 3)
          r += (w & 7) != 1;
        return r;
      };
      int best = 1000;
      U z = w;
      for (int j = 0; j < ln; ++j) {
        int t = 3 * (ln / 2);
        int u = count(z >> t), v = count(z & ((1ULL << t) - 1));
        int score = 30 * max(u, v) + u;
        if (score < best) {
          w = z;
          best = score;
        }
        z = (z >> 3) | ((z & 7) << (3 * ln - 3));
      }
      int n = len(w);
      U a = w >> (3 * (n / 2)), b = w & ((1ULL << (3 * (n / 2))) - 1);
      indices.push_back(
          {half(a), half(b), half(reverseword(b)), half(reverseword(a))});
    }
  }
  template <int N> void eval(int row, vector<int> &ans, vector<Grad> &g) {
    using Dense = array<array<uint16_t, N>, N>;
    vector<Sparse<N>> op(nlab + 1);
    for (int j = 1; j <= nlab; j++)
      op[j].make(element(row, j));
    vector<Dense> T(halves.size());
    for (int j = 0; j < N; j++)
      T[0][j][j] = 1;
    // Matrix of a word transposed; append a letter by multiplying on the left.
    for (int i = 1; i < (int)halves.size(); i++) {
      auto [p, b] = halves[i];
      auto &A = op[b];
      auto &V = T[p];
      auto &W = T[i];
      if (A.off.empty()) {
        for (int j = 0; j < N; j++) {
          unsigned z = A.diag[j];
          for (int k = 0; k < N; k++)
            W[j][k] = z * V[j][k] % prime;
        }
      } else {
        unsigned buf[N][N];
        for (int j = 0; j < N; j++) {
          unsigned z = A.diag[j];
          for (int k = 0; k < N; k++)
            buf[j][k] = z * V[j][k];
        }
        for (auto [j, l, m] : A.off)
          for (int k = 0; k < N; k++)
            buf[l][k] += m * V[j][k];
        for (int j = 0; j < N; j++)
          for (int k = 0; k < N; k++)
            W[j][k] = buf[j][k] % prime;
      }
    }
    if (!g.empty()) {
      vector<Sparse<N>> elem(81);
      for (int i = 0; i < 81; i++) {
        Mat m{};
        m[i / 9][i % 9] = 1;
        elem[i].make(m);
      }
      for (int i = 0; i < g.size(); i++) {
        int a = gradidx[i][0], b = gradidx[i][1];
        int sign = len(grads[i]) % 2 ? 1 : -1;
        auto val = [&](int j, int k) {
          return int(T[a][j][k]) + (N == 84 ? sign * int(T[b][j][k]) : 0);
        };
        for (int h = 0; h < 81; h++) {
          int x = g[i][h];
          if (h % 10 == 0) {
            for (int j = 0; j < N; j++)
              x += val(j, j) * elem[h].diag[j];
          }
          for (auto [j, l, m] : elem[h].off)
            x += m * val(j, l);
          g[i][h] = mod(x);
        }
      }
    }
    unordered_map<int, int> ti;
    vector<Dense> trans;
    trans.reserve(halves.size());
    for (auto &ids : indices)
      for (int k : {1, 3})
        if (!ti.count(ids[k])) {
          int i = ids[k];
          ti[i] = trans.size();
          trans.emplace_back();
          for (int j = 0; j < N; j++)
            for (int k = 0; k < N; k++)
              trans.back()[j][k] = T[i][k][j];
        }
    auto tr = [&](int a, int b) {
      unsigned long long v = 0;
      int d = ti.at(b);
      for (int i = 0; i < N; i++) {
        unsigned s = 0;
        for (int j = 0; j < N; j++)
          s += T[a][i][j] * trans[d][i][j];
        v += s;
      }
      return int(v % prime);
    };
    for (int i = 0; i < (int)words.size(); i++) {
      auto [a, b, c, d] = indices[i];
      int u = tr(a, b);
      if (N == 84)
        u += (len(words[i]) % 2 ? -1 : 1) * tr(c, d);
      ans[i] = mod(ans[i] + u);
    }
  }
  vector<int> get(int row, vector<Grad> &g) {
    vector<int> z(words.size());
    g.assign(grads.size(), Grad{});
    eval<81>(row, z, g);
    eval<84>(row, z, g);
    return z;
  }
};
using Key = array<int, 9>;
struct Hash {
  size_t operator()(const Key &k) const {
    U f = 17;
    for (auto x : k)
      f = f * 1213741 + x;
    return mix(f);
  }
};
using Terms = unordered_map<Key, int, Hash>;
struct Col {
  string repr;
  Terms terms;
  bool marked = false;
};
struct Shape {
  int q;
  vector<int> height, base, lab;
  Shape(string shape) {
    for (int j = 0; j < dig(shape[0]); j++) {
      base.push_back(lab.size());
      int i = 0;
      for (char c : shape)
        if (dig(c) > j)
          lab.push_back(++i);
      height.push_back(i);
    }
    q = lab.size();
  }
  void walk(Col &c, const vector<int> &len, const vector<int> &p, int row,
            int s, EvalPlan &ep) {
    if (row == height.size() || height[row] == 1) {
      Key key{};
      int k = 0, z = 0;
      for (int u : len) {
        U w = 0;
        for (int i = 0; i < u; i++)
          w = 8 * w + lab[p[k++]];
        if (c.marked && z < 2) {
          U v = reverseword(w);
          if (v == w && u % 2 == 0)
            return;
          if (v < w && u % 2 == 0)
            s = -s;
          key[z++] = ep.grad(min(v, w)) + 1;
          continue;
        }
        auto [v, e] = canon(w);
        if (!e)
          return;
        s *= e;
        key[z++] = ep.add(v) + 1;
      }
      if (c.marked) {
        if (key[0] > key[1])
          swap(key[0], key[1]);
        sort(key.begin() + 2, key.begin() + z);
      } else
        sort(key.begin(), key.begin() + z);
      c.terms[key] += s;
      return;
    }
    int b = base[row], h = height[row];
    auto go = [&](auto &&self, int k, int sign) -> void {
      if (k + 1 == h) {
        walk(c, len, p, row + 1, sign, ep);
        return;
      }
      for (int j = k; j < h; ++j) {
        swap(lab[b + k], lab[b + j]);
        self(self, k + 1, j == k ? sign : -sign);
        swap(lab[b + k], lab[b + j]);
      }
    };
    go(go, 0, s);
  }
  void column(Col &c, const string &rec, EvalPlan &ep) {
    vector<int> nums, p;
    bool slash = false;
    for (char i : rec) {
      if (i == '/') {
        slash = true;
        continue;
      }
      (slash ? p : nums).push_back(dig(i));
    }
    if (c.marked) {
      assert(nums.size() >= 2);
      for (int k = 0; k < 2; k++)
        assert(nums[k] >= 7 && nums[k] <= 10);
    }
    assert(nums.size() <= 9);
    for (auto n : nums)
      assert(n >= 2);
    assert(p.size() == q && accumulate(nums.begin(), nums.end(), 0) == q);
    auto v = p;
    sort(v.begin(), v.end());
    for (int i = 0; i < q; i++)
      assert(v[i] == i);
    c.repr = rec;
    walk(c, nums, p, 0, 1, ep);
    for (auto it = c.terms.begin(); it != c.terms.end();) {
      if (!it->second)
        it = c.terms.erase(it);
      else
        ++it;
    }
  }
};
struct Rank {
  vector<vector<int>> all;
  int n = 0;
  Rank(int m) : all(m) {}
  bool add(vector<int> x) {
    for (int j = 0; j < (int)x.size(); j++)
      if (x[j]) {
        if (all[j].empty()) {
          int z = inv(x[j]);
          for (int k = j; k < (int)x.size(); k++)
            x[k] = mod(x[k] * z);
          all[j] = std::move(x);
          n++;
          return true;
        }
        int z = x[j];
        for (int k = j; k < (int)x.size(); k++)
          x[k] = mod(x[k] - z * all[j][k]);
      }
    return false;
  }
};
int evalcol(const Col &c, const vector<int> &row, const vector<Grad> &g) {
  long long x = 0;
  for (auto &[w, z] : c.terms) {
    int y = c.marked ? inner(g[w[0] - 1], g[w[1] - 1]) : 1;
    for (int j = c.marked ? 2 : 0; j < 9 && w[j]; j++)
      y = mod(y * row[w[j] - 1]);
    x += z * y;
  }
  return mod(x);
}

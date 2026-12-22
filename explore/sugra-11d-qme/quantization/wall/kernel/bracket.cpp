#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <set>
#include <string>
#include <unordered_map>
#include <vector>
using namespace std;
using U = uint64_t;
constexpr int prime = 1009, N = 28, D = 4;
int mod(long long a) {
  int r = a % prime;
  return r < 0 ? r + prime : r;
}
int inv(int a) {
  int z = 1;
  for (int k = prime - 2; k; k /= 2, a = mod(a * a))
    if (k & 1)
      z = mod(z * a);
  return z;
}
int digit(char a) { return a <= '9' ? a - '0' : a - 'a' + 10; }

U mix(U x) {
  x ^= x >> 29;
  x *= 0xbf58476d1ce4e5b9ULL;
  x ^= x >> 31;
  x *= 0x94d049bb133111ebULL;
  x ^= x >> 29;
  return x;
}
int q, nrows, kmax;
// Arithmetic in F_p[t]/(t^2). For K_17 only the constant term is used.

struct J {
  int a = 0, b = 0;
  J operator*(const J &f) const {
    return {mod(a * f.a), mod(a * f.b + b * f.a)};
  }
  J operator+(const J &f) const { return {mod(a + f.a), mod(b + f.b)}; }
};
struct M {
  int a[2][D][D] = {};
};
using Row = array<int, N>;
using Pair = array<J, 2>;
using Test = array<Pair, N>;
int A[N][65][D][D];
void prep() {
  for (int r = 0; r < N; r++)
    for (int s = 0; s < 65; s++)
      for (int i = 0; i < D; i++)
        for (int j = 0; j < D; j++) {
          int k = j ^ 1;
          A[r][s][i][j] =
              (j % 2 ? 1 : -1) * int(mix(1234567ULL * r + 10000 * s +
                                         100 * min(i, k) + max(i, k) + 77) %
                                     prime);
        }
}
J value(const int w[], int n, int r) {
  M m;
  for (int i = 0; i < D; i++)
    m.a[0][i][i] = 1;
  for (int k = 0; k < n; k++) {
    int u = w[k];
    M b;
    for (int h = 0; h <= kmax; h++)
      for (int j = 0; j < D; j++) {
        int idx = h - (j >= 2);
        if (idx < 0)
          continue;
        for (int i = 0; i < D; i++) {
          int v = 0;
          for (int l = 0; l < D; l++)
            v += m.a[idx][i][l] * A[r][u][l][j];
          b.a[h][i][j] = mod(v);
        }
      }
    m = b;
  }
  J z;
  for (int i = 0; i < D; i++) {
    z.a += m.a[0][i][i];
    z.b += m.a[1][i][i];
  }
  z.a = mod(z.a);
  z.b = mod(z.b);
  return z;
}
// For each oriented rotation cycle keep its full value and the sum
// of its values after merging one adjacent pair into a bracket.
unordered_map<U, Test> tracecache;
const Test &trace(U w) {
  auto [it, fresh] = tracecache.try_emplace(w);
  if (fresh) {
    int n = 0, a[20], b[20];
    for (U x = w; x; x >>= 3)
      a[n++] = x & 7;
    reverse(a, a + n);
    for (int r = 0; r < nrows; r++) {
      it->second[r][0] = value(a, n, r);
      if (n < 3)
        continue;
      for (int k = 0; k < n; k++) {
        int i = a[k], j = a[(k + 1) % n];
        if (i == j)
          continue;
        b[0] = 8 * max(i, j) + min(i, j);
        for (int t = 1; t < n - 1; t++)
          b[t] = a[(k + t + 1) % n];
        J v = value(b, n - 1, r);
        if (i < j) {
          v.a = -v.a;
          v.b = -v.b;
        }
        it->second[r][1] = it->second[r][1] + v;
      }
    }
  }
  return it->second;
}
struct Plan {
  vector<int> p, len;
};
using Key = array<U, 9>;
struct Hash {
  size_t operator()(const Key &k) const {
    U u = 0;
    for (auto x : k)
      u = 7919 * u + x;
    return mix(u);
  }
};
using Terms = unordered_map<Key, int, Hash>;
struct Shape {
  vector<int> heights, base, lab;
  Shape(string s) {
    for (int j = 0; j < digit(s[0]); j++) {
      int h = 0;
      base.push_back(lab.size());
      for (char a : s)
        if (digit(a) > j)
          lab.push_back(++h);
      assert(h <= 7);
      heights.push_back(h);
    }
    assert(lab.size() == q);
  }
  void emit(const Plan &a, int sign, Terms &out) {
    Key k{};
    int u = 0, z = 0;
    for (int n : a.len) {
      if (n == 2) {
        int x = lab[a.p[z]], y = lab[a.p[z + 1]];
        k[u++] = 8 * max(x, y) + min(x, y);
        z += 2;
        continue;
      }
      U fw = 0, rv = 0;
      for (int j = 0; j < n; ++j) {
        int x = lab[a.p[z++]];
        fw = 8 * fw + x;
        rv |= U(x) << (3 * j);
      }
      U f = fw, b = rv;
      for (int j = 1; j < n; j++) {
        f = (f >> 3) | ((f & 7) << (3 * n - 3));
        fw = min(fw, f);
        b = (b >> 3) | ((b & 7) << (3 * n - 3));
        rv = min(rv, b);
      }
      if (n % 2 && fw == rv)
        return;
      if (n % 2 && fw > rv)
        sign = -sign;
      k[u++] = min(fw, rv);
    }
    sort(k.begin(), k.begin() + u);
    out[k] += sign;
  }
  void walk(const Plan &a, int i, int sign, Terms &out) {
    if (i == heights.size() || heights[i] == 1) {
      emit(a, sign, out);
      return;
    }
    int b = base[i], h = heights[i];
    auto go = [&](auto &&self, int k, int z) -> void {
      if (k + 1 == h) {
        walk(a, i + 1, z, out);
        return;
      }
      for (int j = k; j < h; ++j) {
        swap(lab[b + k], lab[b + j]);
        self(self, k + 1, j == k ? z : -z);
        swap(lab[b + k], lab[b + j]);
      }
    };
    go(go, 0, sign);
  }
};
bool column(Shape &sh, const Plan &plan, Row *piv) {
  Terms t;
  sh.walk(plan, 0, 1, t);
  Row u{};
  for (auto &[k, z] : t)
    if (z) {
      Test f{};
      for (int r = 0; r < nrows; r++)
        f[r][0].a = 1;
      for (auto w : k) {
        if (!w)
          break;
        auto &v = trace(w);
        for (int i = 0; i < nrows; i++) {
          f[i][1] = f[i][1] * v[i][0] + f[i][0] * v[i][1];
          f[i][0] = f[i][0] * v[i][0];
        }
      }
      for (int r = 0; r < nrows; r++) {
        int v = f[r][1].a + int(mix(55432ULL * r + 901) % prime) * f[r][1].b;
        u[r] = mod(u[r] + 1LL * z * mod(v));
      }
    }
  for (int j = 0; j < nrows; j++)
    if (u[j]) {
      if (piv[j][j]) {
        int v = u[j];
        for (int i = j; i < nrows; ++i)
          u[i] = mod(u[i] - v * piv[j][i]);
      } else {
        int v = inv(u[j]);
        for (int i = j; i < nrows; ++i)
          piv[j][i] = mod(u[i] * v);
        return true;
      }
    }
  return false;
}
int main(int argc, char **argv) {
  assert(argc == 2);
  q = atoi(argv[1]);
  assert(q == 18 || q == 19);
  kmax = q - 18;
  prep();
  string s;
  int m;
  int count = 0, total = 0;
  while (cin >> s >> m) {
    nrows = m + 3;
    assert(m >= 1 && nrows <= N);
    Shape sh(s);
    Row piv[N]{};
    tracecache.clear();
    for (int col = 0; col < m; col++) {
      Plan a;
      string rec;
      cin >> rec;
      int j = 0;
      while (j < rec.size() && rec[j] != '/')
        a.len.push_back(digit(rec[j++]));
      assert(j < rec.size());
      for (++j; j < rec.size(); ++j)
        a.p.push_back(digit(rec[j]));
      assert(a.p.size() == q && accumulate(a.len.begin(), a.len.end(), 0) == q);
      assert(*min_element(a.len.begin(), a.len.end()) >= 2 &&
             a.len.size() <= 9);
      auto h = a.p;
      sort(h.begin(), h.end());
      for (int z = 0; z < q; ++z)
        assert(h[z] == z);
      bool ok = column(sh, a, piv);
      if (!ok) {
        cerr << q << " " << s << " missing column " << col << endl;
        return 1;
      }
    }
    ++count;
    total += m;
  }
  cout << q << " bracket tests " << count << " types " << total
       << " independent columns" << endl;
}

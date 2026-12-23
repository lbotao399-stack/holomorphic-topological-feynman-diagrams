#include <algorithm>
#include <array>
#include <cassert>
#include <iostream>
#include <map>
#include <unordered_map>
#include <vector>

#ifdef NDEBUG
#error "Assertions required"
#endif

using namespace std;
constexpr int p = 251, N = 7, W = 44;
using mon = array<int, N>;
using vec = vector<int>;
using mat = vector<vec>;
vector<int> gon(int q) {
  if (q < 0)
    return {};
  if (!q)
    return {0};
  return {q * (3 * q - 1) / 2, q * (3 * q + 1) / 2};
}
int inverse(int x) {
  assert(0 < x && x < p);
  int z = 1;
  for (int y = p - 2; y; y >>= 1) {
    if (y & 1)
      z = z * x % p;
    x = x * x % p;
  }
  return z;
}
struct ranker {
  vector<vector<pair<int, int>>> rows;
  int rk = 0;
  ranker(int n) : rows(n) {}
  void add(vec a) {
    int n = a.size();
    assert(n == (int)rows.size());
    for (int i = 0; i < n; ++i) {
      int f = (a[i] % p + p) % p;
      if (!f)
        continue;
      auto &r = rows[i];
      if (r.empty()) {
        ++rk;
        int z = inverse(f);
        r.emplace_back(i, 1);
        for (int j = i + 1; j < n; ++j) {
          int d = ((a[j] % p + p) * z) % p;
          if (d)
            r.emplace_back(j, d);
        }
        return;
      }
      for (auto [k, w] : r)
        a[k] = (a[k] - f * w) % p;
    }
  }
};
struct term {
  int k, a, c;
  vec w;
};
vector<term> ops;
int R, T; // relative variables and alternating tail variables
long long code(mon const &m) {
  long long z = 0;
  for (int i = 0; i < R; ++i)
    z = W * z + m[i];
  return z;
}
vector<vector<mon>> mbase;
vector<unordered_map<long long, int>> mix;
void enumerate(int i, int left, int d, mon x) {
  if (i == R) {
    if (!left) {
      mix[d][code(x)] = mbase[d].size();
      mbase[d].push_back(x);
    }
  } else
    for (int r = i > R - T ? x[i - 1] + 1 : 0; r <= left; ++r) {
      x[i] = r;
      enumerate(i + 1, left - r, d, x);
    }
}
void basis(int d) {
  mbase.clear();
  mix.clear();
  mbase.resize(d + 1);
  mix.resize(d + 1);
  for (int j = 0; j <= d; ++j)
    enumerate(0, j, j, {});
}
struct datum {
  int D, L;
  vec a;
  mat c;
  map<pair<int, int>, vector<vector<pair<int, int>>>> cache;
  int dim(int d) const { return d >= 0 ? (int)mbase[d].size() : 0; }
  int space(int q) const {
    int z = 0;
    for (int k : gon(q))
      z += dim(D - k);
    return z;
  }
  int offset(int q, int k) const {
    int z = 0;
    for (int x : gon(q)) {
      if (x == k)
        return z;
      z += dim(D - x);
    }
    assert(false);
  }
  vec act(int d, int t, vec const &x) {
    assert(d + (int)t <= D);
    // Action of p^(t+1) d/dp on the polynomial dual.
    auto &y = cache[{d, t}];
    if (y.empty())
      for (auto m : mbase[d]) {
        auto &row = y.emplace_back();
        auto append = [&](mon b, int w) {
          for (int i = R - T; i < R; ++i)
            for (int j = i; j > R - T; --j) {
              if (b[j] == b[j - 1])
                return;
              if (b[j] > b[j - 1])
                break;
              swap(b[j], b[j - 1]);
              w = -w;
            }
          row.emplace_back(mix[d + t].at(code(b)), w);
        };
        for (int i = 0; i < R; ++i) {
          int w = m[i] + (t + 1) * (1 - a[i + 1]);
          for (int j = 0; j <= R; ++j)
            w += c[i + 1][j];
          if (w) {
            mon b = m;
            b[i] += t;
            append(b, w);
          }
          for (int j = i + 1; j < R; ++j)
            if (c[i + 1][j + 1])
              for (int k = 1; k < t; ++k) {
                mon b = m;
                b[i] += k;
                b[j] += t - k;
                append(b, c[i + 1][j + 1]);
              }
        }
      }
    vec out(dim(d + t));
    for (int i = 0; i < dim(d); ++i)
      if (x[i])
        for (auto [k, w] : y[i])
          out[k] = (out[k] + w * x[i]) % p;
    for (auto &z : out)
      z %= p;
    return out;
  }
  int rank(int q) {
    if (q <= 0 || R == 0)
      return 0;
    ranker v(space(q - 1));
    for (int k : gon(q))
      for (int i = 0; i < dim(D - k); ++i) {
        vec z(space(q - 1));
        for (auto &e : ops)
          if (e.k == k) {
            int d = D - k;
            vec x(dim(d));
            x[i] = e.c;
            for (auto it = e.w.rbegin(); it != e.w.rend(); ++it) {
              x = act(d, *it, x);
              d += *it;
            }
            assert(d == D - e.a);
            int o = offset(q - 1, e.a);
            for (int j = 0; j < (int)x.size(); ++j)
              z[o + j] += x[j];
          }
        v.add(z);
      }
    return v.rk;
  }
};
int main() {
  int n;
  cin >> n;
  while (n--) {
    int k, a, c, l;
    cin >> k >> a >> c >> l;
    vec w(l);
    for (int &x : w)
      cin >> x;
    ops.push_back({k, a, c, w});
  }
  int m, r, b;
  int prev = -1;
  while (cin >> m >> r >> b >> n) {
    R = r - 1;
    assert(R <= N);
    T = r - b;
    if (R * 10 + T != prev)
      basis(40), prev = 10 * R + T;
    int q = 10 - m - r;
    int mx = 0;
    long long dim = 0, total = 0, rank_in = 0, rank_out = 0;
    for (int i = 0; i < n; ++i) {
      datum z;
      long long mult;
      cin >> mult >> z.L;
      assert(mult > 0);
      z.D = z.L - R;
      assert(0 <= z.D && z.D <= 40);
      if (R > 0 && q >= 4)
        assert(z.D < 35);
      z.a.resize(r);
      for (auto &v : z.a)
        cin >> v;
      z.c = mat(r, vec(r));
      for (int s = 0; s < r; ++s)
        for (int t = s + 1; t < r; ++t) {
          cin >> z.c[s][t];
          z.c[t][s] = z.c[s][t];
        }
      assert(cin);
      assert(z.space(q) < 4000);
      mx = max(mx, z.space(q));
      int u = z.rank(q + 1), v = z.rank(q);
      int defect = z.space(q) - u - v;
      assert(defect >= 0);
      assert(defect == 0 || m == 3 || m == 4);
      dim += z.space(q);
      rank_in += u;
      rank_out += v;
      if (defect) {
        assert(mult < 1000000000);
        total += mult * defect;
      }
    }
    cout << m << " " << r << " " << b << " " << n << " " << mx << " " << dim
         << " " << rank_in << " " << rank_out << " " << total << endl;
  }
}

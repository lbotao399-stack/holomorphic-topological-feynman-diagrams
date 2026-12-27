#include <algorithm>
#include <array>
#include <cassert>
#include <iostream>
#include <map>
#include <random>
#include <vector>

using namespace std;

constexpr int P = PRIME, M = 7;
using V = array<int, 3>;
using W = array<int, M>;
using Frame = array<V, M>;
using Row = vector<int>;
int md(int q) { return (q % P + P) % P; }
int inv[P];
mt19937 gen(734);
struct Elim {
  vector<Row> arr;
  int d, r = 0;
  vector<int> end;
  Elim(int d) : arr(d), d(d), end(d, 0) {}
  int add(Row &x) {
    int h = d, ticks = 0;
    while (h && !x[h - 1])
      --h;
    for (int a = 0; a < h; ++a) {
      if ((x[a] %= P) == 0)
        continue;
      auto &t = arr[a];
      if (t.empty()) {
        int c = inv[x[a]];
        for (int j = a; j < h; ++j)
          x[j] = x[j] % P * c % P;
        while (h && !x[h - 1])
          --h;
        end[a] = h;
        x.resize(h);
        swap(t, x);
        ++r;
        return a;
      }
      int c = P - x[a], b = end[a];
      h = max(h, b);
      x[a] = 0;
      for (int j = a + 1; j < b; ++j)
        x[j] += t[j] * c;
      if (++ticks == 1024) {
        for (int j = a + 1; j < h; ++j)
          x[j] %= P;
        ticks = 0;
      }
    }
    return -1;
  }
};
struct Wave {
  Frame p{}, u{};
  Wave(int n) {
    for (int i = 0; i < n; ++i) {
      for (int j = 0; j < 3; ++j)
        p[i][j] = gen() % P;
      int a = gen() % P, b = gen() % P;
      u[i] = {md(-a * p[i][1] - b * p[i][2]), a * p[i][0] % P, b * p[i][0] % P};
    }
  }
};
int dot(const V &a, const V &b) {
  return (a[0] * b[0] + a[1] * b[1] + a[2] * b[2]) % P;
}
int minor(const Frame &f, int mask, bool desc) {
  if (!mask)
    return 1;
  int i = __builtin_popcount(mask) - 1;
  assert(i <= 2);
  int j = desc ? 2 - i : i, x = 0, s = 1;
  for (int k = M - 1; k >= 0; --k)
    if (mask >> k & 1) {
      x += s * f[k][j] * minor(f, mask ^ (1 << k), desc);
      s = -s;
    }
  return md(x);
}
using Col = vector<int>;
// Evaluate a highest column, or its bracket on a specified pair.
// Each moving factor is a + t*b, and the requested order is degree in t.
struct Func {
  int a[176]{}, b[176]{};
  void fill(int *r, const Frame &p, const Frame &u, int n) {
    for (int mask = 1; mask < (1 << n); ++mask)
      if (__builtin_popcount(mask) <= 3) {
        r[mask] = minor(p, mask, false);
        r[mask + 64] = minor(u, mask, true);
      }
    for (int i = 0; i < n; ++i)
      for (int j = 0; j < n; ++j)
        r[128 + 6 * i + j] = dot(u[i], p[j]);
  }
  int evaluate(const Col &c) {
    int q = 1;
    for (auto i : c)
      q = q * a[i] % P;
    return q;
  }
  int act(const Col &c, const Col &moving, int degree, int other) {
    bool rev = degree > other;
    if (rev)
      degree = other;
    assert(0 <= degree && degree <= 32);
    int r[33] = {1}, h = 0;
    int numer = 1;
    for (int l = 0; l < (int)c.size(); ++l) {
      int j = c[l];
      if (!moving[l])
        numer = numer * a[j] % P;
      else {
        h++;
        for (int k = min(degree, h); k > 0; --k)
          r[k] =
              (r[k] * (rev ? b[j] : a[j]) + r[k - 1] * (rev ? a[j] : b[j])) % P;
        r[0] = r[0] * (rev ? b[j] : a[j]) % P;
      }
    }
    return r[degree] * numer % P;
  }
};
int sign(W t, int n) {
  int x = 1;
  for (int i = 0; i < n; ++i)
    for (int j = 0; j < i; ++j)
      if (t[i] < t[j])
        x = -x;
  return x;
}
// A profile consists of sorted strict orders, then the labelled orders.
struct Slot {
  int n, d, off;
  W orders{};
  vector<Col> cols, mv[6];
  vector<W> perms;
  void setup(int m, int base, int h) {
    n = m;
    off = base;
    for (int i = 0; i < n; ++i)
      cin >> orders[i];
    int c;
    cin >> d >> c;
    for (int k = 0; k < c; ++k) {
      int sz;
      cin >> sz;
      assert(sz <= 32);
      Col x(sz);
      for (auto &t : x) {
        cin >> t;
        assert(0 < t && t < 176);
      }
      cols.push_back(x);
    }
    W q{0, 1, 2, 3, 4, 5, 6};
    do {
      bool ok = true;
      for (int i = 0; i < n; ++i)
        if (orders[i] != orders[q[i]])
          ok = false;
      if (ok)
        perms.push_back(q);
    } while (next_permutation(q.begin(), q.begin() + h));
    assert(c >= d);
    shuffle(cols.begin(), cols.end(), gen);
    Elim el(c);
    for (int k = 0; k < d + max(32, d / 16) && el.r < d; ++k) {
      Wave w(n);
      Row x(c);
      for (auto &q : perms) {
        Frame p{}, u{};
        Func f;
        for (int i = 0; i < n; ++i) {
          p[i] = w.p[q[i]];
          u[i] = w.u[q[i]];
        }
        int s = sign(q, n);
        f.fill(f.a, p, u, n);
        for (int i = 0; i < c; ++i)
          x[i] += s * f.evaluate(cols[i]);
      }
      for (auto &v : x)
        v = md(v);
      el.add(x);
    }
    vector<Col> good;
    for (int i = 0; i < c; ++i)
      if (!el.arr[i].empty())
        good.push_back(std::move(cols[i]));
    if (el.r != d) {
      cerr << "rank " << el.r << " expected " << d << " order";
      for (int i = 0; i < n; ++i)
        cerr << " " << orders[i];
      cerr << " columns " << c << endl;
      exit(4);
    }
    cols.swap(good);
    for (int k = 0; k < n; ++k)
      for (auto &c : cols) {
        Col z;
        for (auto t : c)
          z.push_back(t < 128 ? ((t >> k) & 1)
                              : (((t - 128) / 6 == k) || ((t - 128) % 6 == k)));
        assert(count(z.begin(), z.end(), 1) == orders[k] + 1);
        mv[k].push_back(std::move(z));
      }
  }
};
struct Assign {
  int x, y, k, s;
  W q;
  Slot *A;
};
int main() {
  ios::sync_with_stdio(false);
  cin.tie(nullptr);
  for (int i = 1; i < P; ++i)
    for (int j = 1; j < P; ++j)
      if (i * j % P == 1)
        inv[i] = j;
  int n, h, a, b, goal;
  while (cin >> n >> h >> a >> b >> goal) {
    assert(n > 0 && n <= 6 && 0 <= h && h <= n);
    vector<Slot> slots(a);
    map<W, Slot *> by;
    int d = 0;
    for (auto &S : slots) {
      S.setup(n, d, h);
      d += S.d;
      by[S.orders] = &S;
    }
    Elim el(d);
    for (int z = 0; z < b; ++z) {
      W m{};
      for (int i = 0; i <= n; ++i)
        cin >> m[i];
      int rows;
      cin >> rows;
      // The bracket can use two strict slots or a strict slot and a label.
      // Sort only the remaining strict orders. The sign includes the
      // displacement of the fused argument from first position.
      vector<Assign> terms;
      for (int x = 0; x <= h; ++x)
        for (int y = x + 1; y <= n; ++y) {
          W ord{}, q{};
          vector<int> v;
          for (int k = 0; k <= h; ++k)
            if (k != x && k != y)
              v.push_back(k);
          if (y <= h)
            v.push_back(x);
          auto val = [&](int i) { return i == x ? m[x] + m[y] - 1 : m[i]; };
          stable_sort(v.begin(), v.end(),
                      [&](int i, int j) { return val(i) < val(j); });
          for (int t = h + 1; t <= n; ++t)
            v.push_back(y == t ? x : t);
          for (int i = 0; i < n; ++i) {
            q[i] = v[i];
            ord[i] = val(v[i]);
          }
          if (!by.count(ord))
            continue;
          auto &S = *by[ord];
          for (auto &perm : S.perms) {
            W map0{}, q0{};
            int k = -1;
            for (int i = 0; i < n; ++i) {
              int j = map0[i] = q[perm[i]];
              if (j == x)
                k = i;
              q0[i] = (j == x ? -1 : j);
            }
            int s = ((x + y) % 2 ? -1 : 1) * sign(q0, n);
            terms.push_back({x, y, k, s, map0, &S});
          }
        }
      int lost = 0;
      for (int rep = 0; rep < rows && el.r < goal && lost <= 6; ++rep) {
        Wave w(n + 1);
        Row r(d);
        for (auto &v : terms) {
          int x = v.x, y = v.y, k = v.k;
          Frame p{}, u{};
          for (int i = 0; i < n; ++i) {
            p[i] = w.p[v.q[i]];
            u[i] = w.u[v.q[i]];
          }
          Func f;
          int z0 = dot(w.u[y], w.p[x]), z1 = dot(w.u[x], w.p[y]);
          for (int j = 0; j < 3; ++j)
            u[k][j] = md(-z0 * w.u[x][j]);
          f.fill(f.a, p, u, n);
          p[k] = w.p[y];
          for (int j = 0; j < 3; ++j)
            u[k][j] = z1 * w.u[y][j] % P;
          f.fill(f.b, p, u, n);
          auto &S = *v.A;
          for (int j = 0; j < S.d; ++j)
            r[S.off + j] += v.s * f.act(S.cols[j], S.mv[k][j], m[y], m[x]);
        }
        for (auto &v : r)
          v = md(v);
        if (el.add(r) < 0)
          ++lost;
        else
          lost = 0;
      }
    }
    cout << n << " " << d << " " << el.r << endl;
  }
}

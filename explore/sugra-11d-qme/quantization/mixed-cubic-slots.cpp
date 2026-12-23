#include <algorithm>
#include <array>
#include <bit>
#include <cassert>
#include <cstdint>
#include <unordered_map>
#include <utility>
#include <vector>
using namespace std;
namespace {
constexpr int N = 160, P = 1009, Z = 65536, R = 256, Y = 1;
int rem(int64_t a) {
  int r = a % P;
  return r < 0 ? r + P : r;
}
int inv(int a) {
  assert(rem(a));
  int t = 1;
  a = rem(a);
  for (int j = P - 2; j; j >>= 1) {
    if (j & 1)
      t = t * a % P;
    a = a * a % P;
  }
  return t;
}
int fac[N + 1], ifac[N + 1], invtab[N * 4 + 1];
struct Init {
  Init() {
    fac[0] = ifac[0] = 1;
    for (int i = 1; i <= 4 * N; i++) {
      invtab[i] = inv(i);
      if (i <= N)
        fac[i] = fac[i - 1] * i % P, ifac[i] = ifac[i - 1] * invtab[i] % P;
    }
  }
} init;
int binom(int a, int b) { return fac[a] * ifac[b] % P * ifac[a - b] % P; }
using Poly = unordered_map<int, int>;
void add(Poly &a, int k, int v) {
  if (!v)
    return;
  auto [p, ins] = a.try_emplace(k, 0);
  p->second = rem(p->second + v);
  if (!p->second)
    a.erase(p);
}
void plus(Poly &a, Poly const &b, int m = 1, int shift = 0) {
  for (auto [i, v] : b)
    add(a, i + shift, v * m);
}
Poly mul(Poly const &a, Poly const &b) {
  Poly h;
  for (auto [i, u] : a)
    for (auto [j, v] : b)
      add(h, i + j, u * v);
  return h;
}
Poly diff(Poly const &a, int d) {
  Poly h;
  for (auto [i, v] : a) {
    int n = (i / d) % 256;
    if (n)
      h[i - d] = n * v % P;
  }
  return h;
}
const Poly Q{{R, 1}, {Z + Y, -1}, {3 * Y, -1}}, Qy{{Z, -1}, {2 * Y, -3}};
struct Slot {
  int j, k;
};
struct State {
  Poly u, v, t, d, g, h;
};
struct Work {
  int l, end;
  Slot a[3];
  int w[8] = {};
  unordered_map<int, int> mm, ps;
  State s[8];
  Work(int n, int *i) : l(n), end((1 << n) - 1) {
    for (int k = 0; k < n; k++)
      a[k] = {i[2 * k], i[2 * k + 1]};
    for (int m = 1; m <= end; m++) {
      for (int j = 0; j < n; j++)
        if (m >> j & 1)
          w[m] += 3 * a[j].j + a[j].k - 1;
      assert(0 < w[m] && w[m] < 125);
    }
  }
  // Coefficient of t^(w[m]-(3j+r-3)) along the translation flow.
  int moment(int j, int r, int m) {
    int d = 3 * j + r - 3;
    if (r < 2 || 2 * j + r < 2 || d > w[m])
      return 0;
    if (r == 2) {
      if (m == 0 && j == 0)
        return rem(-24 * invtab[5]);
      if (popcount((unsigned)m) == 1) {
        auto t = a[countr_zero((unsigned)m)];
        if (t.j == j)
          return ifac[t.k];
      }
      return 0;
    }
    int key = ((j + 256) * 512 + r) * 8 + m;
    auto prev = mm.find(key);
    if (prev != mm.end())
      return prev->second;
    int64_t x = (w[m] - d + 1) * moment(j, r - 1, m) -
                24 * (r - 1) * moment(j + 1, r - 2, m);
    for (int k = 0; k < l; k++)
      if (m >> k & 1)
        x += int64_t(r - 1) * (2 * a[k].j + 5) * ifac[a[k].k] *
             moment(j + 1 - a[k].j, r - 2, m ^ (1 << k));
    int den = 2 * j + 2 * r + 1;
    assert(den > 0 && den <= 4 * N);
    return mm[key] = rem(rem(x) * invtab[den]);
  }
  int psi(int j, int m) {
    if (!m && j == 1)
      return 1;
    int r = w[m] + 3 - 3 * j;
    if (r < 2 || 2 * j + r < 2)
      return 0;
    int key = (j + 256) * 8 + m;
    auto prev = ps.find(key);
    if (prev != ps.end())
      return prev->second;
    int x = rem((2 * j + 1) * invtab[3]);
    for (int i = 0; i < r; i++)
      x = rem(x * (2 * j + 3 + 2 * i)) * invtab[2] % P;
    return ps[key] = x * ifac[r] % P * moment(j, r, m) % P;
  }
  // Coefficient of the square of the radial density.
  int fc(int n, int m) {
    int64_t x = 0;
    for (int l = m;; l = (l - 1) & m) {
      int r = m ^ l;
      int a = max(1, (w[l] + 1) / 3), b = max(1, (w[r] + 1) / 3);
      for (int j = n + 1 - b; j <= a; j++)
        x += psi(j, l) * psi(n + 1 - j, r);
      if (!l)
        break;
    }
    return rem(x);
  }
  // Solve the planar and fibre changes by descending y powers.
  void solve(int m) {
    auto &[u, v, t, d, g, h] = s[m];
    Poly f;
    for (int j = 0; j <= (w[m] + 3) / 3; j++) {
      int z = fc(j, m);
      if (!z)
        continue;
      for (int k = 0; k <= j; k++)
        add(f, Z * k + R * (j - k) + k + w[m] + 3 - 3 * j,
            z * binom(j, k) * (k % 2 ? -1 : 1));
    }
    for (int a = (m - 1) & m; a; a = (a - 1) & m) {
      int b = m ^ a;
      plus(g, mul(s[a].u, s[b].t), -1);
      plus(g, mul(s[a].t, s[b].t), -3, Y);
      for (int c = (b - 1) & b; c; c = (c - 1) & b)
        plus(g, mul(s[a].t, mul(s[c].t, s[b ^ c].t)), -1);
      plus(h, mul(s[a].d, s[b].d));
      plus(f, mul(s[a].g, s[b].h), -1);
    }
    plus(f, g, -1);
    plus(f, mul(Q, h), -1);
    vector<Poly> b(w[m] + 5);
    for (auto [i, x] : f)
      b[i % 256][i - i % 256] = x;
    for (int l = (int)b.size() - 1; l >= 2; l--) {
      int n = l - 2, r = -invtab[2 * n + 3];
      plus(t, b[l], r, n);
      plus(b[l - 2], b[l], (2 * n + 1) * r, Z);
      if (n)
        plus(b[l - 3], b[l], -2 * n * r, R);
    }
    plus(u, b[1], -1);
    v = b[0];
    d = diff(t, Y);
    plus(g, v);
    plus(g, u, -1, Y);
    plus(g, mul(Qy, t));
    plus(h, d, 2);
  }
  // Inverse Jacobian for at most three labelled variations.
  void run(int *out) {
    for (int i = 1; i <= end; i++)
      solve(i);
    Poly h;
    plus(h, diff(s[end].u, Z), -1);
    plus(h, diff(s[end].v, R), -1);
    for (int i = 0; i < l; i++) {
      auto &a = s[1 << i], &b = s[end ^ (1 << i)];
      if (l > 1)
        for (int k = 0; k < 4; k++) {
          auto p = mul(k & 1 ? a.u : a.v, k & 2 ? b.u : b.v);
          plus(h, diff(diff(p, k & 1 ? Z : R), k & 2 ? Z : R),
               l == 2 ? invtab[2] : 1);
        }
    }
    if (l == 3)
      for (int k = 0; k < 8; k++) {
        Poly f{{0, 1}};
        for (int i = 0; i < 3; i++)
          f = mul(f, (k >> i & 1) ? s[1 << i].u : s[1 << i].v);
        for (int i = 0; i < 3; i++)
          f = diff(f, (k >> i & 1) ? Z : R);
        plus(h, f, -1);
      }
    for (auto [i, v] : h) {
      assert(!(i % 256) && 2 * (i / Z) + 3 * (i / R % 256) == w[end]);
      out[i / Z] = v;
    }
  }
};
} // namespace
extern "C" void jetdensity(int n, int *a, int *out) {
  assert(n >= 1 && n <= 3);
  Work t(n, a);
  t.run(out);
}

// Read a block of sparse rows. Each row is a length followed by pairs
// (column,value). Pivots are retained across blocks.
namespace {
vector<vector<pair<int, int>>> pivots;
int rank_count;
} // namespace
extern "C" void start_rank(int size) {
  assert(0 < size && size < 100000);
  pivots.clear();
  pivots.resize(size);
  rank_count = 0;
}
extern "C" int reduce_block(int size, const uint32_t *block, uint64_t length) {
  assert(size > 0 && size <= int(pivots.size()));
  vector<int64_t> x(size);
  uint64_t pos = 0;
  while (pos < length) {
    int entries = block[pos++];
    assert(entries > 0 && entries <= size && pos + 2 * entries <= length);
    fill(x.begin(), x.end(), 0);
    for (int i = 0; i < entries; i++) {
      int k = block[pos++], v = block[pos++];
      assert(0 <= k && k < size && 0 < v && v < P);
      x[k] += v;
    }
    for (int j = size - 1; j >= 0; j--) {
      int a = rem(x[j]);
      if (!a)
        continue;
      if (pivots[j].empty()) {
        int b = inv(a);
        for (int i = 0; i <= j; i++) {
          int v = rem(x[i]) * b % P;
          if (v)
            pivots[j].push_back({i, v});
        }
        rank_count++;
        break;
      }
      for (auto [k, v] : pivots[j])
        x[k] -= a * v;
    }
  }
  return rank_count;
}

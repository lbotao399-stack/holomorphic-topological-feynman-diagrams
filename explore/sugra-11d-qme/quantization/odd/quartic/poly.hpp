#include "form.hpp"
using Key = uint64_t;
using Terms = vector<pair<Key, int>>;
constexpr int sh[5] = {0, 4, 8, 11, 14};
constexpr int maskbits[5] = {15, 15, 7, 7, 3};
int expv(Key k, int i, int row) {
  return (k >> (i * 16 + sh[row])) & maskbits[row];
}
int alpha(Key k, int i) { return (k >> (48 + i * 4)) & 15; }
Key symbol(int label, int row) {
  if (label >= 4)
    return Key(row + 1) << (48 + (label - 4) * 4);
  assert(label < 3);
  return Key(1) << (16 * label + sh[row]);
}
int factorial[16];
int weight(Key k) {
  int a = 1;
  for (int i = 0; i < 3; i++)
    for (int row = 0; row < 5; row++)
      a = (a * factorial[expv(k, i, row)]) % P;
  return a;
}
// t_4=0. Permute the four labels and take t_i-t_4.
using MapMat = array<array<int, 8>, 8>;
MapMat rawMap() {
  MapMat m{};
  for (int i = 0; i < 8; i++)
    if (i != 3)
      m[i][i] = 1;
  for (int i = 0; i < 3; i++)
    m[3][i] = -1;
  return m;
}
MapMat testMap(Four x) {
  MapMat m{};
  for (int i = 0; i < 4; i++) {
    m[i + 4][x[i] + 4] = 1;
    if (i < 3) {
      if (x[i] < 3)
        m[i][x[i]] = 1;
      if (x[3] < 3)
        m[i][x[3]] = -1;
    }
  }
  return m;
}
Terms compact(Terms v) {
  sort(v.begin(), v.end(), [](auto a, auto b) { return a.first < b.first; });
  int n = 0;
  for (int i = 0; i < int(v.size());) {
    int j = i;
    int64_t c = 0;
    while (j < int(v.size()) && v[j].first == v[i].first)
      c += v[j++].second;
    int a = md(c);
    if (a)
      v[n++] = {v[i].first, a};
    i = j;
  }
  v.resize(n);
  return v;
}
struct Expand {
  array<Terms, 256> mono;
  Expand(MapMat m) {
    mono[0] = {{0, 1}};
    for (int mask = 1; mask < 256; mask++) {
      int row = __builtin_popcount(mask) - 1;
      if (row >= 5)
        continue;
      Terms v;
      int sign = 1;
      for (int a = 7; a >= 0; a--)
        if (mask >> a & 1) {
          for (int j = 0; j < 8; j++)
            if (m[a][j])
              for (auto [k, t] : mono[mask ^ (1 << a)])
                v.emplace_back(k + symbol(j, row), sign * t * m[a][j]);
          sign = -sign;
        }
      mono[mask] = compact(std::move(v));
    }
  }
  Terms eval(Mono g) const {
    sort(g.begin(), g.end(), [&](int a, int b) {
      return pair(mono[a].size(), a) < pair(mono[b].size(), b);
    });
    Terms r = {{0, 1}};
    for (int a : g) {
      if (mono[a].empty())
        return {};
      if (mono[a].size() == 1) {
        auto [k, c] = mono[a][0];
        for (auto &[x, v] : r) {
          x += k;
          v = v * c % P;
        }
        continue;
      }
      Terms z;
      z.reserve(r.size() * mono[a].size());
      for (auto [k, c] : mono[a])
        for (auto [x, v] : r)
          z.emplace_back(k + x, c * v);
      r = compact(std::move(z));
    }
    return r;
  }
};
vector<Expand> dualE;
void setup() {
  init();
  factorial[0] = 1;
  for (int i = 1; i < 16; i++)
    factorial[i] = factorial[i - 1] * i % P;
  for (int j = 0; j < 4; j++) {
    Four p = {0, 1, 2, 3};
    swap(p[3], p[j]);
    dualE.emplace_back(testMap(p));
  }
}
Key key(Key k) {
  int a = uint16_t(k) + (alpha(k, 0) << 16),
      b = uint16_t(k >> 16) + (alpha(k, 1) << 16),
      c = uint16_t(k >> 32) + (alpha(k, 2) << 16);
  if (a > b)
    swap(a, b);
  if (b > c)
    swap(b, c);
  if (a > b)
    swap(a, b);
  return Key(a) | (Key(b) << 20) | (Key(c) << 40) | (Key(alpha(k, 3)) << 60);
}
int stab(Key sorted) {
  int a = sorted & 1048575, b = (sorted >> 20) & 1048575,
      c = (sorted >> 40) & 1048575;
  return a == c ? 6 : a == b || b == c ? 2 : 1;
}
Terms dualpoly(const Mono &g) {
  Terms z;
  for (auto &e : dualE) {
    auto l = e.eval(g);
    for (auto [k, v] : l) {
      Key x = key(k);
      z.emplace_back(x, md(v * weight(k) * stab(x)));
    }
  }
  return compact(std::move(z));
}
Mono minmap(const Mono &g) {
  // Choose the label whose elimination is least expensive.
  int best = 1e9;
  int j = 0;
  for (int i = 0; i < 4; i++) {
    int cost = 1;
    for (int m : g)
      if (m >> i & 1)
        cost *= 4 - __builtin_popcount(m & 15);
    if (cost < best) {
      best = cost;
      j = i;
    }
  }
  for (auto &t : trans)
    if (t[1 << j] == 8) {
      Mono x;
      for (int m : g)
        x.push_back(abs(t[m]));
      return x;
    }
  assert(false);
  return {};
}
Terms rawpoly(const Mono &g) {
  static Expand r(rawMap());
  Terms z;
  auto gg = minmap(g);
  for (auto &[a, c] : anti(gg)) {
    auto l = r.eval(a);
    for (auto [k, x] : l)
      z.emplace_back(k, x * c);
  }
  return compact(std::move(z));
}
long long total_raw, total_dual, max_raw, max_dual;
void accumulate(const Shape &shape, const Mat &G) {
  long long r = 0, d = 0;
  Shape s = shape;
  for (auto &g : G) {
    auto raw = rawpoly(g);
    r += raw.size();
    Mono x;
    do {
      x = s.candidate(true);
    } while (x.empty());
    auto u = dualpoly(x);
    d += u.size();
  }
  total_raw += r;
  total_dual += d;
  max_raw = max(max_raw, r);
  max_dual = max(max_dual, d);
  cout << s.w << s.m << " raw " << r << " dual " << d << " time " << timing()
       << endl;
}

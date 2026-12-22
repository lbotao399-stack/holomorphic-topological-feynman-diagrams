// Evaluate the two families of E7 Cartan tests on the same symmetric matrices.
#ifdef NDEBUG
#error The verification requires assertions
#endif
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <vector>

using namespace std;
using U = uint64_t;
constexpr int S = 8;
using T = __int128_t;
void show(T x) {
  if (x < 0) {
    cout << '-';
    show(-x);
    return;
  }
  if (x >= 10)
    show(x / 10);
  cout << char('0' + int(x % 10));
}
U mix(U x) {
  x ^= x >> 29;
  x *= 0xbf58476d1ce4e5b9ULL;
  x ^= x >> 31;
  x *= 0x94d049bb133111ebULL;
  x ^= x >> 29;
  return x;
}
struct J {
  T a = 0, b = 0;
  J operator*(J x) const { return {a * x.a, a * x.b + b * x.a}; }
  J operator+(J x) const { return {a + x.a, b + x.b}; }
  J operator*(int x) const { return {a * x, b * x}; }
  void operator+=(J x) {
    a += x.a;
    b += x.b;
  }
  J down() const {
    assert(a % 24 == 0 && b % 24 == 0);
    return {a / 24, b / 24};
  }
};
using V = array<int, S>;
using I = array<V, S>;
using W = array<J, S>;
using M = array<W, S>;
int B[63][8], H[28][8], P[28][8][8];
struct pairij {
  int x, y, sg;
};
vector<pairij> pairs;
struct Item {
  int t, a, b, c;
};
vector<Item> expr;
bool use[63][63];
vector<int> req[63];
J zz[63][63][7], tr[7];
constexpr int len = 6;
struct Dot {
  int allow = 0;
  int l[8], k[8];
  J val() const {
    J y{1, 0};
    for (int i = 0; i < allow; i++)
      y = y * zz[l[i] / 63][l[i] % 63][k[i]];
    return y;
  }
  void add(int i, int j, int t) {
    while (t) {
      assert(allow < 7);
      l[allow] = 63 * i + j;
      k[allow] = t % 10;
      allow++;
      t /= 10;
      use[i][j] = 1;
    }
  }
};
struct Rule {
  int singled = 0;
  vector<Dot> pos, neg;
  Rule(int t, int a, int b, int c) {
    if (t == -1)
      singled = a;
    else if (t <= -2) {
      for (int i = (t == -2 ? 0 : 36); i < (t == -2 ? 36 : 63); i++) {
        Dot d;
        d.add(i, i, a);
        pos.push_back(d);
      }
    } else {
      int w = 0;
      for (int z = b; z; z /= 10)
        w++;
      assert(t == 4);
      for (auto [i, j, s] : pairs) {
        Dot d;
        d.add(i, i, a);
        d.add(i, j, b);
        d.add(j, j, c);
        if ((w & 1) && s < 0)
          neg.push_back(d);
        else
          pos.push_back(d);
      }
    }
  }
  J value() const {
    if (singled)
      return tr[singled];
    J v{};
    for (auto &x : pos)
      v += x.val();
    for (auto &x : neg) {
      auto r = x.val();
      v.a -= r.a;
      v.b -= r.b;
    }
    return v;
  }
};
vector<Rule> rules;
// Input F is 24 times C. Store 24 times each power of C.
void eval(const M &F) {
  M power{};
  for (int j = 0; j < 8; j++)
    power[j][j].a = 24;
  for (int k = 1; k <= len; k++) {
    M m{};
    for (int u = 0; u < 8; u++)
      for (int v = 0; v < 8; v++) {
        T a = 0, b = 0;
        for (int i = 0; i < 8; i++) {
          auto s = power[u][i], t = F[i][v];
          a += s.a * t.a;
          b += s.b * t.a + s.a * t.b;
        }
        m[u][v] = J{a, b}.down();
      }
    power = m;
    J z{};
    for (int i = 0; i < 8; i++)
      z += power[i][i];
    tr[k] = z.down();
    for (int i = 0; i < 63; i++)
      if (!req[i].empty()) {
        W v{};
        for (int j = 0; j < 8; j++)
          for (int t = 0; t < 8; t++) {
            v[j].a += power[j][t].a * B[i][t];
            v[j].b += power[j][t].b * B[i][t];
          }
        for (int j : req[i]) {
          J u{};
          for (int t = 0; t < 8; t++) {
            u.a += v[t].a * B[j][t];
            u.b += v[t].b * B[j][t];
          }
          zz[i][j][k] = u.down();
        }
      }
  }
}
I rnd(int r) {
  I m{};
  for (int i = 0; i < 7; i++)
    for (int j = 0; j < 7; j++)
      m[i][j] =
          int(mix(7321 + 1234567ULL * r + 131 * min(i, j) + max(i, j)) % 3) - 1;
  return m;
}
int dot(int s, const I &x) {
  int v = 0;
  for (int i = 0; i < 8; i++)
    for (int j = 0; j < 8; j++)
      v += H[s][i] * x[i][j] * H[s][j];
  return v;
}
M frame(int s, const I &M0, const I &U, const I &V) {
  M temp{}, z{};
  int u = dot(s, U), v = dot(s, V);
  for (int i = 0; i < 8; i++)
    for (int j = 0; j < 8; j++)
      for (int l = 0; l < 8; l++) {
        temp[i][j].a += P[s][i][l] * M0[l][j];
        temp[i][j].b += P[s][i][l] * (u * V[l][j] - v * U[l][j]);
      }
  for (int i = 0; i < 8; i++)
    for (int j = 0; j < 8; j++) {
      for (int l = 0; l < 8; l++) {
        z[i][j].a += temp[i][l].a * P[s][j][l];
        z[i][j].b += temp[i][l].b * P[s][j][l];
      }
    }
  return z;
}

int deriv(const I &m, const I &x) {
  J tab[128]{};
  tab[0].a = 1;
  for (int b = 0; b < 127; b++) {
    int k = __builtin_popcount(b);
    for (int j = 0; j < 7; j++)
      if (!(b >> j & 1)) {
        auto &w = tab[b | 1 << j];
        J z = tab[b] * J{m[k][j], x[k][j]};
        int s = __builtin_parity(b >> (j + 1)) ? -1 : 1;
        w.a += s * z.a;
        w.b += s * z.b;
      }
  }
  return int(tab[127].b);
}
int trace(const I &m) {
  int z = m[6][6];
  for (int i = 0; i < 6; i++)
    z += 2 * m[i][i];
  return z;
}

constexpr int D = 444;
int Q[63][6][7], R[63][7];
struct Term {
  int pos, left, right;
};
struct Word {
  int arg, extra;
};
vector<Term> terms;
vector<Word> words;
void graphs() {
  for (auto &b : Q)
    for (auto &v : b)
      for (auto &j : v)
        cin >> j;
  for (auto &v : R)
    for (auto &j : v)
      cin >> j;
  int n, m;
  cin >> n >> m;
  assert(n > 0 && m == 46200);
  words.resize(n);
  for (auto &w : words)
    cin >> w.arg >> w.extra;
  terms.resize(m);
  for (auto &w : terms)
    cin >> w.pos >> w.left >> w.right;
}

void roots(const I &m, const I &x, const I &y) {
  vector<J> a(28 + words.size());
  T sums[D]{};
  for (int s = 0; s < 63; s++) {
    int u = 0, v = 0;
    for (int i = 0; i < 7; i++)
      for (int j = 0; j < 7; j++)
        u += R[s][i] * x[i][j] * R[s][j], v += R[s][i] * y[i][j] * R[s][j];
    int t = 0;
    auto entry = [&](const int *b, const int *c) {
      J z{};
      for (int k = 0; k < 7; k++)
        for (int l = 0; l < 7; l++) {
          int h = b[k] * c[l];
          z.a += h * m[k][l];
          z.b += h * (u * y[k][l] - v * x[k][l]);
        }
      a[t++] = z;
    };
    for (int i = 0; i < 6; i++)
      for (int j = i; j < 6; j++)
        entry(Q[s][i], Q[s][j]);
    for (int i = 0; i < 6; i++)
      entry(Q[s][i], R[s]);
    entry(R[s], R[s]);
    for (auto [j, k] : words)
      a[t++] = a[j] * a[k];
    for (auto [i, j, k] : terms)
      sums[i] += a[j].a * a[k].b + a[j].b * a[k].a;
  }
  for (int i = 0; i < 198; i++) {
    show(sums[i]);
    cout << " ";
  }
  cout << deriv(m, y) * trace(x) - deriv(m, x) * trace(y) << " ";
  for (int i = 198; i < D; i++)
    cout << int((sums[i] % 1009 + 1009) % 1009) << " ";
}
int main() {
  graphs();
  for (auto &r : B)
    for (auto &j : r)
      cin >> j;
  for (auto &b : P)
    for (auto &r : b)
      for (auto &j : r)
        cin >> j;
  for (auto &r : H)
    for (auto &j : r)
      cin >> j;
  for (int i = 36; i < 63; i++)
    for (int j = 36; j < 63; j++) {
      int s = 0;
      for (int k = 0; k < 8; k++)
        s += B[i][k] * B[j][k];
      if (s == 24 || s == -24)
        pairs.push_back({i, j, s > 0 ? 1 : -1});
    }
  assert(pairs.size() == 270);
  int x, y, z, t;
  while (cin >> t >> x >> y >> z) {
    expr.push_back({t, x, y, z});
    if (t != -4)
      rules.emplace_back(t, x, y, z);
  }
  assert(cin.eof() && expr.size() == 122);
  for (int i = 0; i < 63; i++)
    for (int j = 0; j < 63; j++)
      if (use[i][j])
        req[i].push_back(j);
  for (int r = 0; r < 455; r++) {
    I M0 = rnd(3 * r), U = rnd(3 * r + 1), V = rnd(3 * r + 2);
    roots(M0, U, V);
    vector<T> out(expr.size());
    vector<J> ans(expr.size());
    for (int s = 0; s < 28; s++) {
      auto F = frame(s, M0, U, V);
      eval(F);
      int l = 0;
      for (int i = 0; i < expr.size(); i++) {
        auto [t, a, b, c] = expr[i];
        ans[i] = t == -4 ? (ans[a] * ans[b]) : rules[l++].value();
        out[i] += ans[i].b;
      }
    }
    for (int i = 80; i < expr.size(); i++) {
      show(out[i]);
      cout << ' ';
    }
    cout << endl;
  }
}

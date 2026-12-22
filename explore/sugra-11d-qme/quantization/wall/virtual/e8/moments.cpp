// Root-frame covariants evaluated on a matrix and an infinitesimal direction.
#ifdef NDEBUG
#error This verification uses assertions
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
    assert(a % 8 == 0 && b % 8 == 0);
    return {a / 8, b / 8};
  }
};
using V = array<int, S>;
using I = array<V, S>;
using W = array<J, S>;
using M = array<W, S>;
int B[91][8], H[120][8], P[120][8][8];
struct pairij {
  int x, y, sg;
};
vector<pairij> pairs;
vector<array<int, 3>> triples;
int scalar(int i, int j) {
  int n = 0;
  for (int k = 0; k < 8; k++)
    n += B[i][k] * B[j][k];
  return n;
}

struct Item {
  int t, a, b, c;
};
vector<Item> expr;
bool use[91][91];
vector<int> req[91];
J zz[91][91][9], tr[9];
struct Dot {
  int allow = 0;
  int l[8], k[8];
  J val() const {
    J y{1, 0};
    for (int i = 0; i < allow; i++)
      y = y * zz[l[i] / 91][l[i] % 91][k[i]];
    return y;
  }
  void add(int i, int j, int t) {
    while (t) {
      assert(allow < 8);
      l[allow] = 91 * i + j;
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
      for (int i = (t == -2 ? 0 : 63); i < (t == -2 ? 63 : 91); i++) {
        Dot d;
        d.add(i, i, a);
        pos.push_back(d);
      }
    } else {
      int w = 0;
      for (int z = b; z; z /= 10)
        w++;
      assert(t == 2);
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
// F=64 times the restriction. Store the kth power divided by 8^k.
void eval(const M &F, int len) {
  M power{};
  for (int j = 0; j < 8; j++)
    power[j][j].a = 8;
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
    for (int i = 0; i < 91; i++)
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
I rnd(int seed) {
  I w{};
  for (int i = 0; i < 8; i++)
    for (int j = 0; j < 8; j++)
      w[i][j] = int(mix(seed * 123456789ULL + 1134 * min(i, j) + max(i, j) +
                        1111111) %
                    3) -
                1;
  return w;
}
int dot(int s, const I &x) {
  int v = 0;
  for (int i = 0; i < 8; i++)
    for (int j = 0; j < 8; j++)
      v += H[s][i] * x[i][j] * H[s][j];
  return v;
}
int cross(int s, const I &X, const I &Y) {
  int r = 0;
  for (int a = 0; a < 8; a++)
    for (int b = 0; b < 8; b++)
      for (int c = 0; c < 8; c++)
        r += H[s][a] * H[s][c] * X[a][b] * Y[b][c];
  return r;
}
M frame(int s, const I &M0, const I &U, const I &V, int u, int v) {
  M temp{}, z{};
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
int deriv(const I &M0, const I &U) {
  J table[256] = {};
  table[0] = {1, 0};
  for (int b = 0; b < 255; b++) {
    int r = __builtin_popcount(b);
    for (int i = 0; i < 8; i++)
      if (!(b >> i & 1)) {
        int s = __builtin_parity(b >> (i + 1)) ? -1 : 1;
        table[b | 1 << i] += table[b] * J{M0[r][i], U[r][i]} * s;
      }
  }
  return int(table[255].b);
}
int trace(I x) {
  int t = 0;
  for (int i = 0; i < 8; i++)
    t += x[i][i];
  return t;
}
int mod(T x) {
  int r = int(x % 1009);
  return r < 0 ? r + 1009 : r;
}

// An additional homogeneous polynomial of degree six on the E7 hyperplane.
J three_lines() {
  J out{};
  for (auto [i, j, k] : triples) {
    J x = zz[i][i][1] * zz[j][j][1] * zz[k][k][1];
    out += x * x;
  }
  return out;
}

int main() {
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
  for (int i = 0; i < 63; i++)
    for (int j = 63; j < 91; j++) {
      int x = scalar(i, j);
      assert(x == 0 || x == 4 || x == -4);
      if (x)
        pairs.push_back({i, j, x > 0 ? 1 : -1});
    }
  for (int i = 63; i < 91; i++)
    for (int j = i + 1; j < 91; j++)
      for (int k = j + 1; k < 91; k++)
        if (scalar(i, j) * scalar(j, k) * scalar(k, i) < 0)
          triples.push_back({i, j, k});
  assert(pairs.size() == 756);
  vector<int> degree;
  int x, y, z, t, d;
  while (cin >> t >> x >> y >> z >> d) {
    expr.push_back({t, x, y, z});
    degree.push_back(d);
    if (t != -4)
      rules.emplace_back(t, x, y, z);
  }
  assert(cin.eof() && expr.size() == 318);
  for (int i = 0; i < 91; i++)
    for (int j = 0; j < 91; j++)
      if (use[i][j])
        req[i].push_back(j);
  for (int r = 0; r < 275; r++) {
    I M0 = rnd(3 * r), X = rnd(3 * r + 1), Y = rnd(3 * r + 2);
    vector<T> out(318 + 67 + 2);
    vector<J> ans(318);
    for (int s = 0; s < 120; s++) {
      int ux = dot(s, X), uy = dot(s, Y);
      int vx = cross(s, X, M0), vy = cross(s, Y, M0);
      T m[9]{1};
      for (int k = 0; k < 8; k++)
        m[k + 1] = m[k] * dot(s, M0);
      // Antisymmetric derivative of the coefficient paired with X and Y.
      for (int mode = 0; mode < 2; mode++) {
        M F = frame(s, M0, X, Y, mode ? vx : ux, mode ? vy : uy);
        eval(F, mode ? 6 : 8);
        auto add = [&](int pos, int k, J term) {
          if (!mode)
            out[pos] += m[k] * term.b;
          else {
            out[pos] += m[k - 1] * term.b;
            if (k > 1)
              out[pos] += (k - 1) * m[k - 2] * term.a * (vx * uy - vy * ux);
          }
        };
        int l = 0;
        for (int i = 0; i < (mode ? 67 : 318); i++) {
          auto [kind, a, b, c] = expr[i];
          ans[i] = kind == -4 ? ans[a] * ans[b] : rules[l++].value();
          add((mode ? 318 : 0) + i, 8 - degree[i], ans[i]);
        }
        add(385 + mode, 2, three_lines());
      }
    }
    for (int i = 144; i < 318; i++) {
      show(out[i]);
      cout << ' ';
    }
    cout << deriv(M0, Y) * trace(X) - deriv(M0, X) * trace(Y);
    for (T a : out)
      cout << ' ' << mod(a);
    cout << endl;
  }
}

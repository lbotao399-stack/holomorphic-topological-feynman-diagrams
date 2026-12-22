#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#ifdef NDEBUG
#error Assertions required
#endif
#include <iostream>
#include <numeric>
#include <unordered_map>

using namespace std;
using U = uint64_t;
const int p = 1009, N = 65;
using Vec = array<int, N>;
constexpr int width = N;
int mod(long long x) {
  x %= p;
  return x < 0 ? x + p : x;
}
int inv(int x) {
  int u = 1;
  for (int k = p - 2; k; k >>= 1, x = mod(x * x))
    if (k & 1)
      u = mod(u * x);
  return u;
}
U mix(U x) {
  x ^= x >> 29;
  x *= 0xbf58476d1ce4e5b9ULL;
  x ^= x >> 31;
  x *= 0x94d049bb133111ebULL;
  return x ^ (x >> 29);
}
// Representatives of the 120 pairs of opposite roots, doubled.
using Root = array<int, 8>;
vector<Root> roots;
Vec W[9][120], Z[8][3], det[512], met[64];
int coeff[120][120];
void init() {
  for (int i = 0; i < 8; i++)
    for (int j = i + 1; j < 8; j++)
      for (int s : {-2, 2}) {
        Root v{};
        v[i] = 2;
        v[j] = s;
        roots.push_back(v);
      }
  for (int i = 0; i < 128; i++)
    if (!__builtin_parity(i)) {
      Root v{};
      v[0] = 1;
      for (int j = 1; j < 8; j++)
        v[j] = (i >> (j - 1)) & 1 ? -1 : 1;
      roots.push_back(v);
    }
  assert(roots.size() == 120);
  for (int a = 0; a < 120; a++)
    for (int b = 0; b < 120; b++) {
      int q =
          inner_product(roots[a].begin(), roots[a].end(), roots[b].begin(), 0) /
          4;
      // Average the tensor-Casimir multiplicity over both root signs.
      coeff[a][b] = 12 + 5 * q * q + 2 * (a == b);
    }
  for (int t = 0; t < N; t++) {
    Root E[9]{};
    for (int x = 0; x < 8; x++) {
      for (int j = 0; j < 7; j++)
        E[x][j] = mix(13 + 331ULL * t + 17 * x + j) % p;
      E[x][7] = E[x][6];
      for (int j = 0; j < 3; j++)
        Z[x][j][t] = mix(1871331ULL + 331ULL * t + 17 * x + j) % p;
    }
    E[8][6] = 1;
    E[8][7] = -1;
    for (int x = 0; x < 9; x++)
      for (int i = 0; i < 120; i++)
        W[x][i][t] = mod(
            inner_product(roots[i].begin(), roots[i].end(), E[x].begin(), 0));
    for (int i = 0; i < 8; i++)
      for (int j = i + 1; j < 8; j++)
        for (int l = j + 1; l < 8; l++) {
          int u = 0;
          for (int a = 0; a < 3; a++) {
            int b = (a + 1) % 3, c = (a + 2) % 3;
            u += Z[i][a][t] *
                 mod(Z[j][b][t] * Z[l][c][t] - Z[j][c][t] * Z[l][b][t]);
          }
          det[i * 64 + j * 8 + l][t] = mod(u);
        }
    for (int i = 0; i < 8; i++)
      for (int j = i; j < 8; j++)
        met[i * 8 + j][t] =
            mod(inner_product(E[i].begin(), E[i].end(), E[j].begin(), 0));
  }
}
// Moments on symmetric rows for all fixed Cartan samples.
struct Power {
  Vec val[120]{}, moment[8]{}, trace{};
  void make(U a) {
    for (int j = 0; j < 120; j++) {
      Vec &w = val[j];
      w.fill(1);
      for (int h = 0; a >> (5 * h); h++)
        for (int f = (a >> (5 * h)) & 31; f > 0; f--)
          for (int i = 0; i < width; i++)
            w[i] = mod(w[i] * W[h][j][i]);
      for (int i = 0; i < width; i++)
        trace[i] += w[i];
      for (int k = 0; k < 8; k++)
        if (int u = roots[j][k])
          for (int i = 0; i < width; i++)
            moment[k][i] += u * w[i];
    }
    for (int i = 0; i < width; i++)
      trace[i] = mod(trace[i]);
    for (auto &v : moment)
      for (int i = 0; i < width; i++)
        v[i] = mod(v[i]);
  }
};
struct Hash {
  template <class T> size_t operator()(const T &x) const {
    U s = 0;
    for (auto t : x)
      s = 1777 * s + t;
    return mix(s);
  }
};
using Key = array<U, 3>;
unordered_map<U, Power> powrow;
unordered_map<U, Power> normrow;
unordered_map<Key, Vec, Hash> values;
const Power &row(U a) {
  auto [it, add] = powrow.try_emplace(a);
  if (add)
    it->second.make(a);
  return it->second;
}
const Power &norm(U a) {
  auto [it, add] = normrow.try_emplace(a);
  auto &u = it->second;
  if (add) {
    auto &w = row(a);
    for (int i = 0; i < 120; i++) {
      for (int j = 0; j < 120; j++)
        for (int h = 0; h < width; h++)
          u.val[i][h] += coeff[i][j] * w.val[j][h];
      for (int h = 0; h < width; h++)
        u.val[i][h] = mod(u.val[i][h]);
    }
  }
  return u;
}
const Vec &val(int g, U a, U b) {
  auto [it, add] = values.try_emplace(Key{a, b, U(g)});
  auto &v = it->second;
  if (add) {
    if (!a && !b)
      v.fill(1);
    else if (!b)
      v = row(a).trace;
    else if (g == 88 || g == 812) {
      auto &x = row(a), &y = row(b);
      for (int i = 0; i < width; i++)
        v[i] = mod(x.trace[i] * y.trace[i]);
    } else if (g == 66) {
      auto &x = norm(a), &y = row(b);
      for (int k = 0; k < 120; k++)
        for (int i = 0; i < width; i++)
          v[i] += x.val[k][i] * y.val[k][i];
    } else if (g == 153) {
      // Polarization of G3 on the fifteen and three slots separately.
      static const int choose[4] = {1, -3, 3, -1};
      int c[16][16]{};
      for (int j = 0; j <= 15; j++) {
        c[j][0] = 1;
        for (int i = 1; i <= j; i++)
          c[j][i] = c[j - 1][i] + c[j - 1][i - 1];
      }
      for (int l = 0; l <= 3; l++) {
        int x = mod(choose[l] * inv(c[15][7 - l] * c[3][l] % p));
        auto rec = [&](auto &&self, int j, U first, int u, int v1,
                       int m) -> void {
          if (j == 9) {
            if (u || v1)
              return;
            auto &t = val(77, first, a + b - first);
            for (int h = 0; h < width; h++)
              v[h] = mod(v[h] + m * t[h]);
            return;
          }
          int f = (a >> (5 * j)) & 31, g = (b >> (5 * j)) & 31;
          for (int k = 0; k <= min(u, f); k++)
            for (int b0 = 0; b0 <= min(v1, g); b0++)
              self(self, j + 1, first + (U(k + b0) << (5 * j)), u - k, v1 - b0,
                   mod(1LL * m * c[f][k] * c[g][b0]));
        };
        rec(rec, 0, 0, 7 - l, l, x);
      }
    } else {
      assert(g == 77);
      auto &x = row(a), &y = row(b);
      for (int k = 0; k < 8; k++)
        for (int i = 0; i < width; i++)
          v[i] += x.moment[k][i] * y.moment[k][i];
    }
    for (int i = 0; i < width; i++)
      v[i] = mod(v[i]);
  }
  return v;
}
int digit(char c) { return c >= 'a' ? c - 'a' + 10 : c - '0'; }
struct Plan {
  int g, i;
  array<int, 21> perm{};
  int A, B;
  Plan(int g, int i) : g(g), i(i) {
    int m = g == 812                        ? 8
            : g == 153                      ? 15
            : g == 66 || g == 77 || g == 88 ? g / 11
                                            : g;
    int n = g == 812                        ? 12
            : g == 153                      ? 3
            : g == 66 || g == 77 || g == 88 ? g / 11
                                            : 0;
    A = m - (i == 0);
    B = n - (i == 1);
    assert(A >= 0 && B >= 0 && A + B + (i == 2) < 20);
  }
};
using Terms = unordered_map<Key, int, Hash>;
struct Shape {
  vector<int> lab, ht, base, col;
  Shape(string s) {
    for (int i = 0; i < digit(s[0]); i++) {
      base.push_back(lab.size());
      int h = 0;
      for (char c : s)
        if (digit(c) > i) {
          lab.push_back(h++);
          col.push_back(i);
        }
      ht.push_back(h);
    }
    assert(s.size() <= 8 && lab.size() == 21);
  }
  int code(const Plan &z, int j) const { return col[z.perm[j]]; }
  int mark;
  int group[21]{};
  Terms terms;

  // Group by the two symmetric rows, the metric pairs and the root triple.
  void emit(const Plan &z, int s) {
    int u = lab[z.perm[0]], v = lab[z.perm[1]], w = lab[z.perm[mark]];
    if (u == v || v == w || u == w)
      return;
    if (u > v) {
      swap(u, v);
      s = -s;
    }
    if (v > w) {
      swap(v, w);
      s = -s;
    }
    if (u > v) {
      swap(u, v);
      s = -s;
    }
    int n = 2 + (z.i == 2);
    U a = U(z.i == 0) << 40, b = U(z.i == 1) << 40;
    for (int i = 0; i < z.A; i++) {
      int x = n + i == mark ? 8 : lab[z.perm[n + i]];
      a += 1ULL << (5 * x);
    }
    n += z.A;
    for (int i = 0; i < z.B; i++) {
      int x = n + i == mark ? 8 : lab[z.perm[n + i]];
      b += 1ULL << (5 * x);
    }
    n += z.B;
    if ((z.g == 66 || z.g == 77 || z.g == 88) && a < b)
      swap(a, b);
    unsigned char pairs[10]{};
    int t = 0;
    for (; n < 21; n += 2) {
      int x = lab[z.perm[n]], y = lab[z.perm[n + 1]];
      pairs[t++] = 8 * min(x, y) + max(x, y);
    }
    sort(pairs, pairs + t);
    U c = u * 64 + v * 8 + w;
    for (int j = 0; j < t; j++)
      c = (c << 6) | pairs[j];
    terms[{a, b, c}] += s;
  }
  void walk(const Plan &z, int i, int s) {
    if (i == ht.size() || ht[i] == 1) {
      emit(z, s);
      return;
    }
    int n = ht[i], b = base[i];
    auto go = [&](auto &&self, int j, int mask, int sign) -> void {
      if (j == n) {
        walk(z, i + 1, sign);
        return;
      }
      int lo = 0;
      if (group[b + j])
        for (int k = 0; k < j; k++)
          if (group[b + k])
            lo = lab[b + k] + 1;
      for (int u = lo; u < n; u++)
        if (!(mask >> u & 1)) {
          lab[b + j] = u;
          self(self, j + 1, mask | (1 << u),
               __builtin_parity(mask >> (u + 1)) ? -sign : sign);
        }
    };
    go(go, 0, 0, s);
  }
  Vec eval(const Plan &z) {
    int a = 2 + (z.i == 2), b = a + z.A, stop = b + z.B;
    int end = z.i == 2                    ? 3
              : (z.g == 88 || z.g == 812) ? (z.i ? stop : b)
                                          : stop;
    array<long long, N> total{};
    int count = (21 - stop) / 2;
    // A bracket in an independent factor carries its third root entry there.
    for (mark = z.g == 812 && z.i == 1 ? b : 2; mark < end; mark++) {
      int mask[2] = {};
      bool bad = false;
      for (int j = a; j < stop; j++)
        if (j != mark) {
          int i = (j >= b), bit = 1 << code(z, j);
          if (mask[i] & bit) {
            bad = true;
            break;
          }
          mask[i] |= bit;
        }
      if (bad)
        continue;
      // Restore the factorials omitted by sorting within the alternating
      // triple.
      int mult = 1;
      if (code(z, 0) == code(z, 1))
        mult *= 2;
      mult *= 1 + int(code(z, 0) == code(z, mark)) +
              int(code(z, 1) == code(z, mark));
      group[z.perm[0]] = group[z.perm[1]] = group[z.perm[mark]] = 1;
      terms.clear();
      walk(z, 0, 1);
      group[z.perm[0]] = group[z.perm[1]] = group[z.perm[mark]] = 0;
      for (auto &[k, s] : terms)
        if (s) {
          auto &r = val(z.g, k[0], k[1]);
          Vec v = r;
          U h = k[2];
          for (int j = 0; j < count; j++) {
            auto &y = met[h & 63];
            for (int i = 0; i < width; i++)
              v[i] = mod(v[i] * y[i]);
            h >>= 6;
          }
          assert(h < 512);
          auto &d = det[h];
          for (int i = 0; i < width; i++)
            total[i] += 1LL * s * mult * (d[i] * v[i] % p);
        }
    }
    Vec out{};
    for (int i = 0; i < width; i++)
      out[i] = mod(total[i]);
    if (powrow.size() > 3500)
      powrow.clear();
    if (normrow.size() > 900)
      normrow.clear();
    if (values.size() > 100000)
      values.clear();
    return out;
  }
};
struct Rank {
  Vec row[N]{};
  int rank = 0;
  bool push(Vec x) {
    for (int i = 0; i < width; i++)
      if (x[i]) {
        if (!row[i][i]) {
          int t = inv(x[i]);
          for (int j = i; j < width; j++)
            row[i][j] = mod(x[j] * t);
          rank++;
          return true;
        }
        for (int j = width - 1; j >= i; j--)
          x[j] = mod(x[j] - x[i] * row[i][j]);
      }
    return false;
  }
};

int main() {
  init();
  string s;
  int t;
  while (cin >> s >> t) {
    Shape y(s);
    Rank rank;
    assert(0 < t && t <= N);
    for (int j = 0; j < t; j++) {
      string line;
      assert(cin >> line);
      int k = line.find('/');
      int g = stoi(line.substr(0, k)), i = digit(line.at(k + 1));
      assert(k > 0 && k < 4 && line.at(k + 2) == '/' && line.size() == k + 24);
      assert(g == 0 || g == 8 || g == 12 || g == 14 || g == 18 || g == 20 ||
             g == 88 || g == 66 || g == 77 || g == 153 || g == 812);
      assert((i == 0 && g) || (i == 1 && (g == 153 || g == 812)) ||
             (i == 2 && g != 20 && g != 812));
      Plan z(g, i);
      for (int l = 0; l < 21; l++)
        z.perm[l] = digit(line[k + 3 + l]);
      auto order = z.perm;
      sort(order.begin(), order.end());
      for (int l = 0; l < 21; l++)
        assert(order[l] == l);
      assert(rank.push(y.eval(z)));
    }
    cout << s << " " << rank.rank << endl;
  }
  assert(cin.eof());
}

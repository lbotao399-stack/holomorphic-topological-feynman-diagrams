#include <map>
#include <set>
constexpr int MG = 224, TG = 25;
int nd, nt;
int fac[19];
struct Flag {
  int r, f, m;
};
Flag read(U w) {
  int a = actlen(w >> 32), s = pass(w), m = a ? 2 + s % 2 : 0;
  return {s + m, a - m, m};
}
template <int m> using Row = array<int, m>;
using Line = Row<MG>;
using Short = Row<TG>;
struct Base {
  Line y[2]{};
  Short z[3]{};
};
unordered_map<U, Base> initial;
const Base &val(U w) {
  auto [it, add] = initial.try_emplace(w);
  auto &z = it->second;
  if (!add)
    return z;
  if (w <= 8) {
    z.y[0].fill(w == 1);
    z.y[1].fill(w == 2);
    for (int j = 0; j < 3; j++)
      z.z[j].fill(w == j + 1);
    return z;
  }
  auto go = [&](auto &&self, U w, U x, int s) -> void {
    if (w < 16) {
      U u = ((x << 4) | w) * 11284411ULL;
      for (int h = 0; h < nd; h++)
        for (int k = 0; k < 2; k++)
          z.y[k][h] += s * int(mix(u + h * 9918469ULL + 74717ULL * k) % p);
      for (int h = 0; h < nt; h++)
        for (int k = 0; k < 3; k++)
          z.z[k][h] +=
              s * int(mix(u + h * 9918469ULL + 74717ULL * k + 31415) % p);
      return;
    }
    int l = 4 * ((63 - __builtin_clzll(w)) / 4);
    self(self, w >> 4, (x << 4) | (w & 15), s);
    self(self, w & ((U(1) << l) - 1), (x << 4) | (w >> l), -s);
  };
  go(go, w, 0, 1);
  for (int h = 0; h < nd; h++)
    for (int k = 0; k < 2; k++)
      z.y[k][h] = mod(z.y[k][h]);
  for (int h = 0; h < nt; h++)
    for (int k = 0; k < 3; k++)
      z.z[k][h] = mod(z.z[k][h]);
  return z;
}
struct Table {
  Line y[4]{}, lift[3]{};
  int r;
  int at[3];
  Short z[4][4]{};
  int b, d, m;
  const Line *bin(int n) const {
    for (int i = 0; i < 3; i++)
      if (n == at[i])
        return &lift[i];
    return nullptr;
  }
  const Short *tri(int n) const {
    int x = n % 9 - b, t = n / 9 - d;
    return x >= 0 && t >= 0 && x + t <= m ? &z[x][t] : nullptr;
  }
};

Line coeffs[17][17][3];
int indexof[17][3];
void setup() {
  for (int r : {4, 6, 8, 10, 12, 16})
    for (int b = 0; b <= r; b++) {
      int *idx = indexof[r];
      idx[0] = 0;
      idx[1] = r / 2;
      idx[2] = r;
      for (int h = 0; h < MG; h++) {
        int roll[17] = {1};
        for (int j = 0; j < r; j++) {
          int x = mix(3112345ULL * h + 713 + int(j < b)) % p,
              y = mix(734313ULL * h + 339 + int(j < b)) % p;
          for (int l = j + 1; l >= 0; l--)
            roll[l] = mod(roll[l] * x + (l ? roll[l - 1] * y : 0));
        }
        for (int k = 0; k < 3; k++)
          coeffs[r][b][k][h] = roll[idx[k]];
      }
    }
}
void lift(Table &o) {
  for (int k = 0; k < 3; k++) {
    o.at[k] = indexof[o.r][k];
    for (int h = 0; h < nd; h++) {
      int v = 0;
      for (int i = 0; i <= o.m; i++)
        v += o.y[i][h] * coeffs[o.r][o.b + i][k][h];
      o.lift[k][h] = mod(v);
    }
  }
}
unordered_map<U, Table> polys;
const Table &block(U w) {
  auto [it, add] = polys.try_emplace(w);
  auto &out = it->second;
  if (!add)
    return out;
  auto l = read(w);
  int r = l.r, f = l.f, m = l.m;
  out.r = r;
  int scale = m == 0 ? 2 * r : m == 2 ? 1 : inv(3);
  out.b = get(w, 1);
  out.d = get(w, 2);
  out.m = m;
  if (!m) {
    if (!out.d)
      out.y[0].fill(scale);
    out.z[0][0].fill(scale);
    lift(out);
    return out;
  }
  int a = f + m;
  assert(a <= 8 && m >= 2 && m <= 3);
  const Base *z[3];
  U act = unpack(w >> 32);
  for (int j = 0; j < a; j++) {
    auto rec = [&](auto &&self, U x, int k, int left) -> void {
      if (k == m) {
        assert(!left);
        if (nd && !out.d) {
          for (int i = 0; i < (1 << m); i++) {
            auto &v = out.y[__builtin_popcount(i)];
            auto &v0 = z[0]->y[i & 1], &v1 = z[1]->y[i >> 1 & 1];
            if (m == 2) {
              for (int h = 0; h < nd; h++)
                v[h] += mod(v0[h] * v1[h]);
            } else {
              auto &v2 = z[2]->y[i >> 2 & 1];
              for (int h = 0; h < nd; h++)
                v[h] += mod(v0[h] * v1[h] * v2[h]);
            }
          }
        }
        if (nt) {
          for (int i = 0; i < (m == 2 ? 9 : 27); i++) {
            int q = i % 3, l = i / 3 % 3, g = i / 9;
            auto &v = out.z[(q == 1) + (l == 1) + (g == 1)]
                           [(q == 2) + (l == 2) + (g == 2)];
            auto &v0 = z[0]->z[q], &v1 = z[1]->z[l];
            if (m == 2) {
              for (int h = 0; h < nt; h++)
                v[h] += mod(v0[h] * v1[h]);
            } else {
              auto &v2 = z[2]->z[g];
              for (int h = 0; h < nt; h++)
                v[h] += mod(v0[h] * v1[h] * v2[h]);
            }
          }
        }
        return;
      }
      for (int l = k + 1 == m ? left : 1; l <= left - (m - 1 - k); l++) {
        U word = x & ((U(1) << (4 * l)) - 1);
        if (l == 1 && word > 3)
          continue;
        z[k] = &val(word);
        self(self, x >> (4 * l), k + 1, left - l);
      }
    };
    rec(rec, act, 0, a);
    act = (act >> 4) | ((act & 15) << (4 * a - 4));
  }
  for (int i = 0; i <= m; i++) {
    for (int h = 0; h < nd; h++)
      out.y[i][h] = mod(out.y[i][h] * scale);
    for (int j = 0; i + j <= m; j++)
      for (int h = 0; h < nt; h++)
        out.z[i][j][h] = mod(out.z[i][j][h] * scale);
  }
  lift(out);
  return out;
}
using Ex = array<int, 4>;
map<int, map<Ex, int>> T, D;
void init() {
  setup();
  fac[0] = 1;
  for (int i = 1; i <= 18; i++)
    fac[i] = mod(i * fac[i - 1]);
  for (auto sig : {844, 664}) {
    Ex r{sig / 100, sig / 10 % 10, 4};
    auto rec = [&](auto &&self, Ex x, int n, int s) -> void {
      if (!n) {
        for (int i = 0; i < 3; i++) {
          int b = x[i] % 9, d = x[i] / 9;
          s = mod(1LL * s * fac[b] * fac[d] % p * fac[r[i] - b - d]);
        }
        T[sig][x] = mod(T[sig][x] + s);
        return;
      }
      for (int i = 0; i < 3; i++)
        for (int j = 0; j < 3; j++)
          if (i != j) {
            Ex y = x;
            y[i]++;
            y[j] += 9;
            self(self, y, n - 1, ((i + 1) % 3 == j) ? s : -s);
          }
    };
    rec(rec, Ex{}, 4, sig == 844 ? 588 : 755);
  }
  int h = mod(20160 * 20160);
  auto v = [&](int a, int b) {
    return mod(1LL * h * inv(mod(1LL * a * b * b)));
  };
  D[16][{8}] = mod(-v(16, 1));
  D[124][{6, 2}] = v(48, 28);
  D[4444][{2, 2, 2, 2}] = v(256, 2520);
  Ex a{0, 0, 4, 4};
  do {
    D[4444][a] = mod(105 * 105 * inv(70 * 70 % p));
  } while (next_permutation(a.begin(), a.end()));
  D[88][{0, 8}] = D[88][{8, 0}] = mod(32400);
  D[88][{4, 4}] = mod(2 * v(128, 70));
  D[106][{5, 3}] = v(60, 56);
  D[664][{3, 3, 2}] = mod(-2 * v(288, 560));
  D[844][{0, 4, 4}] = D[844][{8, 0, 0}] = mod(-2 * 9450 * inv(70));
  D[844][{4, 2, 2}] = mod(-2 * v(256, 420));
}
struct Out {
  Line d{};
  Short t{};
};
unordered_map<Key, Out, Hash> results;
const Out &mid(Key k) {
  auto [it, add] = results.try_emplace(k);
  auto &out = it->second;
  if (!add)
    return out;
  int b = 0, sig = 0, sum = 0;
  while (b < 5 && k[b]) {
    if (k[b] & 0xfffff000ULL)
      return out;
    b++;
  }
  if (b > 4)
    return out;
  sort(k.begin(), k.begin() + b,
       [](U x, U y) { return read(x).r > read(y).r; });
  for (int i = 0; i < b; i++) {
    int r = read(k[i]).r;
    sig = 10 * sig + r;
    sum += r;
  }
  if (sum != 16 || !D.count(sig))
    return out;
  const Table *t[4];
  for (int i = 0; i < b; i++)
    t[i] = &block(k[i]);
  for (auto [a, f] : D[sig]) {
    const Line *v[4];
    bool ok = true;
    for (int i = 0; i < b; i++)
      if (!(v[i] = t[i]->bin(a[i]))) {
        ok = false;
        break;
      }
    if (ok)
      for (int h = 0; h < nd; h++) {
        int z = f;
        for (int j = 0; j < b; j++)
          z = mod(z * (*v[j])[h]);
        out.d[h] += z;
      }
  }
  if (nt && b == 3)
    for (auto [a, f] : T[sig]) {
      const Short *v[3];
      bool ok = true;
      for (int i = 0; i < 3; i++)
        if (!(v[i] = t[i]->tri(a[i]))) {
          ok = false;
          break;
        }
      if (ok)
        for (int h = 0; h < nt; h++)
          out.t[h] += mod(1LL * f * (*v[0])[h] * (*v[1])[h] * (*v[2])[h]);
    }
  return out;
}
void addmid(const Terms &ts, vector<int> &v) {
  for (auto &[k, s] : ts)
    if (s) {
      auto &z = mid(k);
      for (int h = 0; h < nd; h++)
        v[nspin + h] = mod(v[nspin + h] + 1LL * s * z.d[h]);
      for (int h = 0; h < nt; h++)
        v[nspin + nd + h] = mod(v[nspin + nd + h] + 1LL * s * z.t[h]);
      if (results.size() > 85000)
        results.clear();
      if (polys.size() > 9000)
        polys.clear();
      if (initial.size() > 26000)
        initial.clear();
    }
}

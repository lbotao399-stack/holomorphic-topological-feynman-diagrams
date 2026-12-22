#include <fstream>
#include <map>
#include <set>
#include <sstream>
constexpr int M = 25;
using Coef = array<int, M>;
using Formula = vector<pair<array<int, 5>, int>>;
map<int, array<Formula, 5>> rules;
int width[5], offsets[5], cap, match;
int factorial[21];
const string groups[5] = {"i", "f3", "d5", "c6", "b52"};
void load(string file) {
  factorial[0] = 1;
  for (int i = 1; i <= 20; i++)
    factorial[i] = mod(factorial[i - 1] * i);
  ifstream in(file);
  string row;
  while (getline(in, row))
    if (row.size()) {
      istringstream f(row);
      string gen, sig;
      f >> gen >> sig;
      int id = find(groups, groups + 5, gen) - groups;
      assert(id < 5);
      int spec = 0;
      array<int, 5> v{};
      int mult = 1;
      for (int j = 0; j < sig.size(); j++) {
        int r = digit(sig[j]);
        spec = spec * 32 + r;
        string c;
        f >> c;
        int a = digit(c[0]), b = digit(c[1]), d = digit(c[2]);
        assert(a + b + d == r);
        mult = mod(1LL * mult * factorial[a] % p * factorial[b] * factorial[d]);
        v[j] = 19 * b + d;
      }
      int z;
      f >> z;
      assert(z > 0 && z < p);
      z = mod(z * mult);
      vector<int> perm(sig.size());
      iota(perm.begin(), perm.end(), 0);
      do {
        bool ok = true;
        array<int, 5> e{};
        for (int j = 0; j < sig.size(); j++)
          if (sig[j] != sig[perm[j]])
            ok = false;
          else
            e[j] = v[perm[j]];
        if (ok)
          rules[spec][id].push_back({e, z});
      } while (next_permutation(perm.begin(), perm.end()));
    }
  assert(!rules.empty());
}
unordered_map<U, array<Coef, 3>> labels;
auto &lab(U x) {
  auto [it, add] = labels.try_emplace(x);
  if (add)
    for (int j = 0; j < 3; j++)
      for (int h = 0; h < cap; h++)
        it->second[j][h] =
            x <= 8 ? int(x == j + 1)
                   : int(mix(x + 9377917ULL * j + 15973ULL * h) % p);
  return it->second;
}
struct HighTable {
  Coef values[4][4]{};
  int b, d;
  const Coef *element(int x) const {
    int i = x / 19 - b, j = x % 19 - d;
    return i >= 0 && i <= 3 && j >= 0 && j <= 3 ? &values[i][j] : nullptr;
  }
};
unordered_map<array<U, 2>, HighTable, Hash> polynomials;
struct RawAct {
  U a[8];
  int n;
};
const HighTable *block(U word, int mask) {
  auto [it, add] = polynomials.try_emplace(array<U, 2>{word, U(mask)});
  auto &out = it->second;
  if (!add)
    return &out;
  auto [r, f, m] = read(word);
  assert(__builtin_popcount(mask) == f && r >= 4);
  int scale = !m ? 2 * r : m == 2 ? 2 : 1;
  out.b = get(word, 1);
  out.d = get(word, 2);
  RawAct base{};
  for (U a = unpack(word >> 32); a; a >>= 4)
    base.a[base.n++] = a & 15;
  reverse(base.a, base.a + base.n);
  auto rec = [&](auto &&self, const RawAct &u, int mask, int s) -> void {
    if (mask) {
      int t = mask & -mask;
      RawAct v{};
      v.n = u.n - 1;
      for (int j = 0; j < u.n; j++) {
        U x = u.a[j], y = u.a[(j + 1) % u.n];
        if (x == y)
          continue;
        v.a[0] =
            9 + (mix(min(x, y) + max(x, y) * 3472391ULL + t * 1198117ULL) >> 1);
        for (int k = 1; k < v.n; k++)
          v.a[k] = u.a[(j + k + 1) % u.n];
        self(self, v, mask ^ t, x > y ? -s : s);
      }
      return;
    }
    for (int j = 0; j < u.n; j++)
      if (u.a[j] > 3 && u.a[j] <= 8)
        return;
    Coef one;
    one.fill(s);
    auto go = [&](auto &&self, int j, int b, int d, const Coef &v) -> void {
      if (j == u.n) {
        auto &l = out.values[b][d];
        for (int h = 0; h < cap; h++)
          l[h] = mod(l[h] + v[h]);
        return;
      }
      U a = u.a[j];
      if (a <= 3)
        self(self, j + 1, b + (a == 2), d + (a == 3), v);
      else {
        auto &y = lab(a);
        for (int t = 0; t < 3; t++) {
          Coef z;
          for (int h = 0; h < cap; h++)
            z[h] = mod(y[t][h] * v[h]);
          self(self, j + 1, b + (t == 1), d + (t == 2), z);
        }
      }
    };
    go(go, 0, 0, 0, one);
  };
  rec(rec, base, mask, scale);
  return &out;
}
using Output = array<Coef, 5>;
unordered_map<Key, Output, Hash> joint;
const Output &high(Key k) {
  auto [it, add] = joint.try_emplace(k);
  auto &out = it->second;
  if (!add)
    return out;
  int b = 0, spec = 0, sum = 0;
  while (b < 5 && k[b]) {
    if (k[b] & 0xfffff000ULL)
      return out;
    b++;
  }
  sort(k.begin(), k.begin() + b,
       [](U x, U y) { return read(x).r > read(y).r; });
  for (int i = 0; i < b; i++) {
    int r = read(k[i]).r;
    sum += r;
    spec = spec * 32 + r;
  }
  if (sum != 18)
    return out;
  auto pos = rules.find(spec);
  if (pos == rules.end())
    return out;
  const HighTable *t[5];
  auto go = [&](auto &&self, int j, int mask) -> void {
    if (j < b) {
      int f = read(k[j]).f;
      for (int a = mask;; a = (a - 1) & mask) {
        if (__builtin_popcount(a) == f) {
          t[j] = block(k[j], a);
          self(self, j + 1, mask ^ a);
        }
        if (!a)
          break;
      }
      return;
    }
    assert(!mask);
    for (int i = 0; i < 5; i++)
      if (width[i]) {
        for (auto &[v, c] : pos->second[i]) {
          const Coef *r[5];
          bool ok = true;
          for (int l = 0; l < b; l++)
            if (!(r[l] = t[l]->element(v[l]))) {
              ok = false;
              break;
            }
          if (!ok)
            continue;
          for (int h = 0; h < width[i]; h++) {
            int z = c;
            for (int l = 0; l < b; l++)
              z = mod(z * (*r[l])[h]);
            out[i][h] += z;
          }
        }
      }
  };
  go(go, 0, (1 << (q - 18)) - 1);
  for (int i = 0; i < 5; i++)
    for (int h = 0; h < width[i]; h++)
      out[i][h] %= p;
  return out;
}
void addhigh(const Terms &ts, vector<int> &v) {
  for (auto &[k, s] : ts)
    if (s) {
      auto &c = high(k);
      for (int i = 0; i < 5; i++)
        for (int h = 0; h < width[i]; h++)
          v[offsets[i] + h] = mod(v[offsets[i] + h] + 1LL * s * c[i][h]);
    }
  if (labels.size() > 100000)
    labels.clear();
  if (joint.size() > 160000)
    joint.clear();
  if (polynomials.size() > 65000)
    polynomials.clear();
}

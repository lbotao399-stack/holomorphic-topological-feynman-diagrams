#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <numeric>
#ifdef NDEBUG
#error "Assertions required"
#endif
#include <string>
#include <unordered_map>
#include <vector>

using namespace std;
using U = uint64_t;
const int p = 1009, N = 16;
int q, remaining[9];
int read36(char t) { return t < 97 ? t - 48 : t - 87; }
int width, additional;
using Vec = array<int, N>;
int mod(long long x) {
  x %= p;
  return x < 0 ? x + p : x;
}
int inv(int x) {
  int y = 1;
  for (int j = p - 2; j; j >>= 1) {
    if (j & 1)
      y = mod(y * x);
    x = mod(x * x);
  }
  return y;
}
U mix(U x) {
  x ^= x >> 29;
  x *= 0xbf58476d1ce4e5b9ULL;
  x ^= x >> 31;
  x *= 0x94d049bb133111ebULL;
  return x ^ (x >> 29);
}
struct Hash {
  template <class T> size_t operator()(const T &x) const {
    U s = 0;
    for (auto t : x)
      s = 1777 * s + t;
    return mix(s);
  }
};
int pos(int block, int label) { return 1 << (3 * (3 * block + label)); }
unordered_map<int, int> coeff;
void det4(int d, int x, int s) {
  if (!d) {
    coeff[x] += s;
    return;
  }
  for (int a = 0; a < 3; a++)
    for (int k = 1; k <= 2; k++)
      det4(d - 1, x + pos(0, a) + pos(1, (a + k) % 3) + pos(2, (a + 2 * k) % 3),
           k == 1 ? s : -s);
}
void setup() {
  det4(4, 0, 1);
  for (auto &[x, w] : coeff)
    for (int t = x; t; t >>= 3)
      for (int i = (t & 7); i > 1; i--)
        w = mod(w * i);
}
struct Cycle {
  int n = 0;
  U a[11]{};
};
struct Variable {
  U x;
  int b;
};
using Key = array<U, 3>;
unordered_map<Key, Vec, Hash> cache;
using Tri = array<Vec, 3>;
unordered_map<U, Tri> cols;
const Tri &val(U x) {
  auto [it, fresh] = cols.try_emplace(x);
  if (fresh) {
    if (x <= 3)
      it->second[x - 1].fill(1);
    else
      for (int k = 0; k < 3; k++)
        for (int i = 0; i < width; i++)
          it->second[k][i] = mix(x + 123451ULL * k + 1993999ULL * i) % p;
  }
  return it->second;
}
// Contract a chosen alternating triple and four ordinary positions in each
// block.
void finishone(Cycle *z, int base, int sign, Vec &out, U aa, U bb, U cc,
               U extraA) {

  Variable extra[5];
  int r = 0;
  for (int i = 1; i <= 2; i++)
    for (int j = 0; j < z[i].n; j++) {
      auto t = z[i].a[j];
      if (t <= 3)
        base += pos(i, t - 1);
      else if (t <= 8)
        return;
      else {
        assert(r < 5);
        extra[r++] = {t, i};
      }
    }
  if (extraA) {
    if (extraA <= 3)
      base += pos(0, extraA - 1);
    else if (extraA <= 8)
      return;
    else {
      assert(r < 5);
      extra[r++] = {extraA, 0};
    }
  }
  assert(r <= 5);

  for (U q : {aa, bb, cc})
    if (q > 3 && q <= 8)
      return;
  auto &a = val(aa), &b = val(bb), &c = val(cc);
  Vec det{};
  for (int i = 0; i < width; i++) {
    int w = 0;
    for (int u = 0; u < 3; u++) {
      int j = (u + 1) % 3, k = (u + 2) % 3;
      w += a[u][i] * mod(b[j][i] * c[k][i] - b[k][i] * c[j][i]);
    }
    det[i] = mod(w * sign);
  }
  auto go = [&](auto &&self, int i, int q, Vec v) -> void {
    if (i == r) {
      auto it = coeff.find(q);
      if (it == coeff.end())
        return;
      for (int j = 0; j < width; j++)
        out[j] = mod(out[j] + v[j] * it->second);
      return;
    }
    auto &e = val(extra[i].x);
    for (int h = 0; h < 3; h++) {
      Vec u{};
      for (int j = 0; j < width; j++)
        u[j] = mod(e[h][j] * v[j]);
      self(self, i + 1, q + pos(extra[i].b, h), u);
    }
  };
  go(go, 0, base, det);
}
void finish(Cycle *z, int base, int sign, Vec &out) {
  auto &a = z[0].a;
  int n = z[0].n;
  assert(n == 3 + additional);
  if (!additional) {
    finishone(z, base, sign, out, a[0], a[1], a[2], 0);
    return;
  }
  // The distinguished bracket occupies an oriented adjacent pair.
  for (int i = 0; i < n; i++)
    for (int j = 2; j < n; j++)
      finishone(z, base, sign, out, a[i], a[(i + 1) % n], a[(i + j) % n],
                a[(i + 5 - j) % n]);
}
// Transpose the successive bracket substitutions.
bool feasible(int d) {
  int need = 0;
  for (int j = 1; j <= 8; j++) {
    int r = remaining[j] - (j <= 3 ? 5 : 0);
    if (r > d)
      return false;
    if (r > 0)
      need += r;
  }
  return need <= 2 * d;
}
void merge(Cycle *z, int base, int sign, int d, Vec &out) {
  if (!d) {
    finish(z, base, sign, out);
    return;
  }
  for (int h = 0; h < 3; h++) {
    Cycle old = z[h];
    int n = old.n;
    if (n < 3 || (!h && n == 3 + additional))
      continue;
    for (int i = 0; i < n; i++) {
      U a = old.a[i], b = old.a[(i + 1) % n];
      if (a == b)
        continue;
      if (a <= 8)
        --remaining[a];
      if (b <= 8)
        --remaining[b];
      if (feasible(d - 1)) {
        z[h].n = n - 1;
        z[h].a[0] =
            9 + (mix(min(a, b) + max(a, b) * 3472391ULL + d * 1198117ULL) >> 1);
        for (int j = 1; j < n - 1; j++)
          z[h].a[j] = old.a[(i + j + 1) % n];
        merge(z, base, a > b ? -sign : sign, d - 1, out);
      }
      if (a <= 8)
        ++remaining[a];
      if (b <= 8)
        ++remaining[b];
    }
    z[h] = old;
  }
}
const Vec &contribution(const Key &key) {
  auto [it, fresh] = cache.try_emplace(key);
  if (!fresh)
    return it->second;
  int base = 0;
  Cycle z[3];
  for (int j = 0; j < 3; j++) {
    base += (key[j] & 511) << (9 * j);
    for (U w = key[j] >> 9; w; w >>= 4)
      z[j].a[z[j].n++] = w & 15;
  }
  merge(z, base, 1, q - 15, it->second);
  if (cols.size() > 50000)
    cols.clear();
  return it->second;
}
struct Plan {
  array<int, 3> f;
  vector<int> perm = vector<int>(q);

  Plan() {
    string v;
    assert(cin >> v);
    assert(v.size() == q + 4 && v[3] == '/');
    for (int j = 0; j < 3; j++) {
      f[j] = v[j] - 48;
      assert(0 <= f[j] && f[j] <= q - 14);
    }
    assert(f[0] && f[1] >= f[2] && f[0] + f[1] + f[2] == q - 14);
    for (int i = 0; i < q; i++)
      perm[i] = v[4 + i] < 'a' ? v[4 + i] - 48 : v[4 + i] - 'a' + 10;
    auto ck = perm;
    sort(ck.begin(), ck.end());
    for (int i = 0; i < q; i++)
      assert(ck[i] == i);
  }
};
struct Shape {
  vector<int> lab, ht, base;
  Shape(string a) {
    for (int i = 0; i < read36(a[0]); i++) {
      base.push_back(lab.size());
      int h = 0;
      for (auto v : a)
        if (read36(v) > i)
          lab.push_back(++h);
      ht.push_back(h);
    }
    assert(lab.size() == q);
    fill_n(remaining, 9, 0);
    for (int l : lab)
      ++remaining[l];
  }
  unordered_map<Key, long long, Hash> terms;
  int group[21]{};
  void emit(const Plan &z, int s) {
    Key k{};
    int pos = 0;
    for (int i = 0; i < 3; i++) {
      int n = z.f[i] ? z.f[i] + 2 + (!i ? additional : 0) : 0;
      U raw = 0, rev = 0;
      for (int j = 0; j < n; j++) {
        int v = lab[z.perm[pos++]];
        raw |= U(v) << (4 * j);
        rev = rev * 16 + v;
      }
      if (n) {
        U r = raw, t = rev;
        for (int j = 1; j < n; j++) {
          r = (r >> 4) | ((r & 15) << (4 * (n - 1)));
          raw = min(raw, r);
          t = (t >> 4) | ((t & 15) << (4 * (n - 1)));
          rev = min(rev, t);
        }
        if (z.f[i] % 2 && raw == rev)
          return;
        if (z.f[i] % 2 && raw > rev)
          s = -s;
        raw = min(raw, rev);
      }
      int count = 0;
      for (int j = n; j < (i == 0 ? 6 : 4) + z.f[i]; j++) {
        int v = lab[z.perm[pos++]];
        assert(v <= 3);
        count += 1 << (3 * (v - 1));
      }
      k[i] = (raw << 9) + count;
    }
    if (k[1] > k[2])
      swap(k[1], k[2]);
    terms[k] += s;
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
      int g = group[b + j], lo = 1, hi = g < 0 ? min(3, n) : n;
      if (g > 0)
        for (int k = 0; k < j; k++)
          if (group[b + k] == g)
            lo = lab[b + k] + 1;
      for (int l = lo; l <= hi; l++)
        if (!(mask & (1 << l))) {
          lab[b + j] = l;
          self(self, j + 1, mask | (1 << l),
               __builtin_parity(mask >> (l + 1)) ? -sign : sign);
        }
    };
    go(go, 0, 0, s);
  }
  Vec eval(const Plan &z) {
    int p1 = 0;
    for (int j = 0; j < 3; j++) {
      int f = z.f[j], a = f ? f + 2 + (!j ? additional : 0) : 0;
      for (int i = 0; i < (j ? 4 : 6) + f; i++)
        group[z.perm[p1++]] = i < a ? (a == 3 ? 1 + j : 0) : -1 - j;
    }
    terms.clear();
    walk(z, 0, 1);
    Vec out{};
    for (auto &[k, s] : terms)
      if (s) {
        auto &v = contribution(k);
        for (int i = 0; i < width; i++)
          out[i] = mod(out[i] + 1LL * s * v[i]);
      }
    if (cache.size() > 100000)
      cache.clear();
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
  setup();
  string name;
  int t;
  while (cin >> name >> t >> additional) {
    assert(name.size() <= 8 && t > 0 && t + 3 <= N);
    assert(additional == 0 || additional == 1);
    q = 0;
    for (char c : name)
      q += read36(c);
    assert(q == 20 || q == 21);
    Shape y(name);
    width = t + 3;
    Rank rank;
    cache.clear();
    cols.clear();
    for (int i = 0; i < t; i++) {
      Plan z;
      assert(rank.push(y.eval(z)));
    }
    assert(rank.rank == t);
    cout << name << " " << rank.rank << endl;
  }
  assert(cin.eof());
}

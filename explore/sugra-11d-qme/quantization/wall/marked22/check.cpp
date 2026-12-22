#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <map>
#include <numeric>
#ifdef NDEBUG
#error Assertions required
#endif
#include <string>
#include <vector>

using namespace std;
using U = uint64_t;
constexpr int p = 1009, M = 44;
int rows, n, rslots;
using V = array<int, M>;
using A = array<V, 3>;
int md(long long z) {
  int r = z % p;
  return r < 0 ? r + p : r;
}
int inv(int x) {
  int z = 1;
  for (int i = p - 2; i; i >>= 1, x = x * x % p)
    if (i & 1)
      z = z * x % p;
  return z;
}
U mix(U a) {
  a ^= a >> 29;
  a *= 0xbf58476d1ce4e5b9ULL;
  a ^= a >> 31;
  a *= 0x94d049bb133111ebULL;
  return a ^ (a >> 29);
}
map<U, A> vals;
void expand(U a, U left, U right, int shift, int sign, A &v) {
  if (a < 16) {
    U w = left | ((a | (right << 4)) << shift);
    for (int k = 0; k < 3; k++)
      for (int h = 0; h < rows; h++)
        v[k][h] += sign * int(mix(w + (U(3 * h + k + 1) << 48)) % p);
    return;
  }
  U x = a & 15;
  expand(a >> 4, left | (x << shift), right, shift + 4, sign, v);
  expand(a >> 4, left, (right << 4) | x, shift, -sign, v);
}
const A &val(U w) {
  auto [it, fresh] = vals.try_emplace(w);
  if (fresh) {
    expand(w, 0, 0, 0, 1, it->second);
    for (auto &v : it->second)
      for (int h = 0; h < rows; h++)
        v[h] = md(v[h]);
  }
  return it->second;
}

constexpr int R = 16;
int n3, n2;
using K = array<U, R>;
using Tri = array<U, 3>;
map<pair<U, U>, A> wedges;
// In ad_u(v), replace each associative monomial of u by its
// right-nested action on v. This uses the representation identity.
void evalBracket(U a, U b, U prefix, int shift, int sgn, A &target) {
  if (a < 16) {
    auto &f = val(prefix | (((b << 4) | a) << shift));
    for (int i = 0; i < 3; i++)
      for (int h = 0; h < rows; h++)
        target[i][h] += sgn * f[i][h];
    return;
  }
  U x = a & 15;
  evalBracket(a >> 4, b, prefix | (x << shift), shift + 4, sgn, target);
  evalBracket(a >> 4, (b << 4) | x, prefix, shift, -sgn, target);
}
const A &wedge(U a, U b) {
  auto [it, fresh] = wedges.try_emplace({a, b});
  if (fresh) {
    evalBracket(a, b, 0, 0, 1, it->second);
    for (auto &v : it->second)
      for (int h = 0; h < rows; h++)
        v[h] = md(v[h]);
  }
  return it->second;
}
A actor{};
map<K, V> values;
// Contract one argument with the marked row vector, and replace
// one other argument by its bracket with the removed word.
const V &eval(K w) {
  auto [it, fresh] = values.try_emplace(w);
  if (!fresh)
    return it->second;
  V &ans = it->second;
  const A *columns[R];
  for (int j = 0; j < rslots; j++)
    columns[j] = &val(w[j]);
  for (int i = 0; i < rslots; i++)
    for (int j = 0; j < rslots; j++)
      if (i != j && w[i] != w[j]) {
        auto x = columns[i], y = columns[j];
        columns[i] = &actor;
        columns[j] = &wedge(w[i], w[j]);
        V t;
        t.fill(1);
        int off = 0;
        for (int z = 0; z < n3; z++) {
          auto &u = *columns[off++];
          auto &v = *columns[off++];
          auto &s = *columns[off++];
          for (int h = 0; h < rows; h++) {
            long long d =
                1LL * u[0][h] * (v[1][h] * s[2][h] - v[2][h] * s[1][h]) +
                1LL * u[1][h] * (v[2][h] * s[0][h] - v[0][h] * s[2][h]) +
                1LL * u[2][h] * (v[0][h] * s[1][h] - v[1][h] * s[0][h]);
            t[h] = md(t[h] * md(d));
          }
        }
        for (int z = 0; z < n2; z++) {
          auto &u = *columns[off++];
          auto &v = *columns[off++];
          for (int h = 0; h < rows; h++)
            t[h] = md(t[h] * md(u[0][h] * v[1][h] - u[1][h] * v[0][h]));
        }
        for (int z = off; z < rslots; z++)
          for (int h = 0; h < rows; h++)
            t[h] = md(t[h] * (*columns[z])[0][h]);
        for (int h = 0; h < rows; h++)
          ans[h] += t[h];
        columns[i] = x;
        columns[j] = y;
      }
  for (int h = 0; h < rows; h++)
    ans[h] = md(ans[h]);
  return ans;
}

int nd(char c) { return c <= '9' ? c - '0' : c - 'a' + 10; }
struct Test {
  using I = array<int, 22>;
  I idx{}, labels{}, groups{}, lens{};
  vector<int> height;
  map<K, int> terms;
  int nt, np, n0, r;

  Test(string s) {
    nt = n3;
    np = n2;
    n0 = 3 * nt + 2 * np;
    r = rslots;
    int pos = 0;
    for (int j = 0; j < nd(s[0]); j++) {
      int h = 0;
      for (char c : s)
        h += nd(c) > j;
      height.push_back(h);
      pos += h;
    }
    assert(pos == n);
  }
  void take(int sign) {
    K w{};
    int k = 0;

    for (int i = 0; i < r; i++) {
      int d = lens[i];
      U v = 0;
      for (int j = 0; j < d; j++)
        v |= U(labels[idx[k++]]) << (4 * j);
      if (d > 1) {
        U b = (v >> (4 * d - 8)) & 15, c = v >> (4 * d - 4);
        if (b == c)
          return;
        if (b > c)
          v ^= ((b ^ c) * 17) << (4 * d - 8), sign = -sign;
      }
      w[i] = v;
    }
    array<Tri, 6> ts{};
    int off = 0;
    for (int i = 0; i < nt + np; i++) {
      int l = i < nt ? 3 : 2;
      for (int j = 0; j < l; j++) {
        for (int jj = j + 1; jj < l; jj++) {
          U &x = w[off + j], &y = w[off + jj];
          if (x == y)
            return;
          if (x > y)
            swap(x, y), sign = -sign;
        }
        ts[i][j] = w[off + j];
      }
      off += l;
    }
    sort(ts.begin(), ts.begin() + nt);
    sort(ts.begin() + nt, ts.begin() + nt + np);
    off = 0;
    for (int i = 0; i < nt + np; i++)
      for (int j = 0; j < (i < nt ? 3 : 2); j++)
        w[off++] = ts[i][j];
    sort(w.begin() + off, w.begin() + r);
    terms[w] += sign;
  }
  void rec(int id, int offset, int sign) {
    if (id == int(height.size())) {
      take(sign);
      return;
    }
    int h = height[id];
    auto walk = [&](auto &&self, int m, int mask, int s) -> void {
      if (m == h) {
        rec(id + 1, offset + h, s);
        return;
      }
      int i = offset + m;
      for (int b = 1; b <= h; b++) {
        if (mask & (1 << b))
          continue;
        bool ok = true;
        if (groups[i] >= 0)
          for (int k = 0; k < i; k++)
            if (groups[k] == groups[i] &&
                (labels[k] == b || (k >= offset && labels[k] > b))) {
              ok = false;
              break;
            }
        if (!ok)
          continue;
        labels[i] = b;
        self(self, m + 1, mask | (1 << b),
             __builtin_parity(mask >> (b + 1)) ? -s : s);
      }
    };
    walk(walk, 0, 0, sign);
  }
  V run() {
    terms.clear();
    groups.fill(-1);
    int k = 0;
    for (int i = 0; i < r; i++) {
      if (lens[i] == 1 && i < n0)
        groups[idx[k]] = i < 3 * nt ? i / 3 : nt + (i - 3 * nt) / 2;
      if (lens[i] > 1)
        groups[idx[k + lens[i] - 1]] = groups[idx[k + lens[i] - 2]] = i + 6;
      k += lens[i];
    }
    rec(0, 0, 1);
    V v{};
    for (auto &[x, m] : terms)
      if (m) {
        auto &u = eval(x);
        for (int j = 0; j < rows; j++)
          v[j] = md(v[j] + 1LL * m * u[j]);
      }
    return v;
  }

  void load() {
    string s;
    assert(cin >> s);
    assert(s.size() == r + 1 + n && s[r] == '/');
    int sum = 0;
    for (int i = 0; i < r; i++) {
      lens[i] = nd(s[i]);
      assert(lens[i] >= 1 && lens[i] <= 7);
      sum += lens[i];
    }
    assert(sum == n);
    for (int i = 0; i < n; i++)
      idx[i] = nd(s[i + r + 1]);
    auto t = idx;
    sort(t.begin(), t.begin() + n);
    for (int i = 0; i < n; i++)
      assert(t[i] == i);
  }
};
int main() {
  string src, shape;
  int goal;
  while (cin >> src >> n >> shape >> goal) {
    assert(src == "555" || src == "844");
    assert(n == 20 || n == 21);
    n3 = nd(src[2]);
    n2 = nd(src[1]) - n3;
    rslots = n3 * 2 + n2 + nd(src[0]);
    rows = goal + 4;
    assert(goal > 0 && rows <= M);
    for (int i = 0; i < 3; i++)
      for (int h = 0; h < rows; h++)
        actor[i][h] = mix(20260000 + 10000 * i + h) % p;
    vals.clear();
    wedges.clear();
    values.clear();
    vector<V> piv(rows);
    Test t(shape);
    int rank = 0;
    for (int k = 0; k < goal; k++) {
      t.load();
      V v = t.run();
      for (int i = 0; i < rows; i++)
        if (v[i]) {
          if (piv[i][i]) {
            int u = v[i];
            for (int j = i; j < rows; j++)
              v[j] = md(v[j] - u * piv[i][j]);
          } else {
            int u = inv(v[i]);
            for (int j = i; j < rows; j++)
              piv[i][j] = md(v[j] * u);
            rank++;
            break;
          }
        }
    }
    assert(rank == goal);
    cout << src << " " << n << " " << shape << " " << rank << endl;
  }
  assert(cin.eof());
}

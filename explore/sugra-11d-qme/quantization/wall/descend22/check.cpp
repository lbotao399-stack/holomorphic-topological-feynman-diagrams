// One bracket in the two shorter rows of the (7,5,5) highest tensor.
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
constexpr int p = 1009, M = 524;
int rows, n;
using V = array<int, M>;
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
unsigned long long mix(unsigned long long a) {
  a ^= a >> 29;
  a *= 0xbf58476d1ce4e5b9ULL;
  a ^= a >> 31;
  a *= 0x94d049bb133111ebULL;
  return a ^ (a >> 29);
}
// A word in successive hexadecimal digits denotes a right-nested bracket.
int weight(int w, int k, int h) {
  return mix(w + (uint64_t(3 * h + k + 1) << 32)) % p;
}
using A = array<V, 3>;
map<int, A> vals;
void expand(int a, int left, int right, int shift, int sign, A &v) {
  if (a < 16) {
    int w = left | ((a | (right << 4)) << shift);
    for (int k = 0; k < 3; k++)
      for (int h = 0; h < rows; h++)
        v[k][h] += sign * weight(w, k, h);
    return;
  }
  int x = a & 15;
  expand(a >> 4, left | (x << shift), right, shift + 4, sign, v);
  expand(a >> 4, left, (right << 4) | x, shift, -sign, v);
}
const A &val(int w) {
  auto [it, fresh] = vals.try_emplace(w);
  if (fresh) {
    expand(w, 0, 0, 0, 1, it->second);
    for (auto &v : it->second)
      for (int h = 0; h < rows; h++)
        v[h] = md(v[h]);
  }
  return it->second;
}
map<pair<int, int>, V> wedges;

void bracket(int a, int b, int prefix, int shift, int sgn, V &target) {
  if (a < 16) {
    auto &f = val(prefix | (((b << 4) | a) << shift))[0];
    for (int h = 0; h < rows; h++)
      target[h] += sgn * f[h];
    return;
  }
  int x = a & 15;
  bracket(a >> 4, b, prefix | (x << shift), shift + 4, sgn, target);
  bracket(a >> 4, (b << 4) | x, prefix, shift, -sgn, target);
}
const V &wedge(int a, int b) {
  auto [it, fresh] = wedges.try_emplace({a, b});
  if (fresh) {
    bracket(a, b, 0, 0, 1, it->second);
    for (int h = 0; h < rows; ++h)
      it->second[h] = md(it->second[h]);
  }
  return it->second;
}
using K = array<int, 18>;
using Tri = array<int, 3>;
struct Block {
  V det{};
  array<V, 3> dx{}, dy{};
};
map<Tri, Block> blocks;
const Block &get(Tri t) {
  auto [it, ok] = blocks.try_emplace(t);
  if (ok) {
    auto &b = it->second;
    for (int j = 0; j < 3; j++) {
      auto &a = val(t[j]), &u = val(t[(j + 1) % 3]), &v = val(t[(j + 2) % 3]);
      for (int h = 0; h < rows; h++) {
        b.det[h] = md(b.det[h] +
                      1LL * a[0][h] * (u[1][h] * v[2][h] - u[2][h] * v[1][h]));
        b.dx[j][h] = md(u[2][h] * v[0][h] - u[0][h] * v[2][h]);
        b.dy[j][h] = md(u[0][h] * v[1][h] - u[1][h] * v[0][h]);
      }
    }
  }
  return it->second;
}
map<K, V> cachev;
const V &evaluate(const K &w, bool rel) {
  auto [it, fresh] = cachev.try_emplace(w);
  if (!fresh)
    return it->second;
  V &out = it->second;
  int L = rel ? 5 : 4, ns = rel ? 17 : 16;
  Tri t[5];
  const Block *b[5];
  for (int i = 0; i < L; ++i) {
    for (int k = 0; k < 3; k++)
      t[i][k] = w[3 * i + k];
    b[i] = &get(t[i]);
  }
  if (!rel) {
    int z = w[17];
    assert(z > 0);
    V d0;
    d0.fill(1);
    for (int i = 0; i < L; ++i) {
      V d{};
      for (int r = 0; r < 3; r++) {
        auto u = t[i];
        u[r] = (u[r] << 4) | z;
        auto &v = get(u).det;
        for (int h = 0; h < rows; h++)
          d[h] += v[h];
      }
      for (int h = 0; h < rows; h++) {
        out[h] = md(out[h] * b[i]->det[h] + d0[h] * d[h]);
        d0[h] = md(d0[h] * b[i]->det[h]);
      }
    }
    for (int i = 3 * L; i < ns; ++i) {
      auto &a = val(w[i])[0], &d = val((w[i] << 4) | z)[0];
      for (int h = 0; h < rows; h++) {
        out[h] = md(out[h] * a[h] + d0[h] * d[h]);
        d0[h] = md(d0[h] * a[h]);
      }
    }
  } else {
    for (int i = 0; i < L; ++i)
      for (int j = 0; j < L; ++j) {
        V r{};
        if (i == j) {
          for (int k = 0; k < 3; ++k) {
            auto &a = val(t[i][k])[0],
                 &b0 = wedge(t[i][(k + 1) % 3], t[i][(k + 2) % 3]);
            for (int h = 0; h < rows; h++)
              r[h] += 2 * a[h] * b0[h];
          }
        } else {
          for (int k = 0; k < 3; ++k)
            for (int l = 0; l < 3; ++l) {
              auto &c = wedge(t[i][k], t[j][l]);
              for (int h = 0; h < rows; ++h)
                r[h] += md(1LL * b[i]->dx[k][h] * b[j]->dy[l][h] * c[h]);
            }
        }
        for (int h = 0; h < rows; h++)
          r[h] = md(r[h]);
        for (int k = 0; k < L; ++k)
          if (k != i && k != j)
            for (int h = 0; h < rows; h++)
              r[h] = md(r[h] * b[k]->det[h]);
        for (int h = 0; h < rows; h++)
          out[h] += r[h];
      }
    for (int j = 15; j < 17; ++j) {
      auto &v = val(w[j])[0];
      for (int h = 0; h < rows; h++)
        out[h] = md(out[h] * v[h]);
    }
  }
  return out;
}
struct Test {
  bool rel;
  array<int, 22> idx{}, wordlen{}, groups{}, labels{};
  int cnt;
  vector<int> block;
  map<K, int> terms;
  Test(string shape) {
    cnt = 0;
    for (int i = 0; i < 12; i++) {
      int h = 0;
      for (char c : shape)
        if ((c >= 'a' ? c - 'a' + 10 : c - '0') > i)
          h++;
      if (!h)
        break;
      block.push_back(h);
      cnt += h;
    }
    assert(cnt == n && shape.size() <= 8);
  }
  void read(string s) {
    int r = rel ? 17 : 16;
    assert(int(s.size()) == r + n + 1 && s[r] == '/');
    for (int i = 0; i < r; i++) {
      wordlen[i] = s[i] - '0';
      assert(wordlen[i] >= 1 && wordlen[i] <= 6);
    }
    assert(accumulate(wordlen.begin(), wordlen.begin() + r, 0) == n - !rel);
    for (int i = 0; i < n; i++)
      idx[i] =
          s[r + 1 + i] >= 'a' ? s[r + 1 + i] - 'a' + 10 : s[r + 1 + i] - '0';
    auto v = idx;
    sort(v.begin(), v.begin() + n);
    for (int i = 0; i < n; i++)
      assert(v[i] == i);
  }
  void take(int sign) {
    K w{};
    int k = 0;
    if (!rel)
      w[17] = labels[idx[k++]];
    int L = rel ? 5 : 4, r = rel ? 17 : 16;
    for (int i = 0; i < r; i++) {
      int d = wordlen[i], v = 0;
      for (int j = 0; j < d; j++)
        v |= labels[idx[k++]] << (4 * j);
      if (d > 1) {
        int b = (v >> (4 * d - 8)) & 15, c = v >> (4 * d - 4);
        if (b == c)
          return;
        if (b > c)
          v ^= ((b ^ c) * 17) << (4 * d - 8), sign = -sign;
      }
      w[i] = v;
    }
    array<Tri, 5> ts;
    for (int i = 0; i < L; i++) {
      for (int j = 0; j < 3; j++)
        for (int k = j + 1; k < 3; k++) {
          auto &x = w[3 * i + j], &y = w[3 * i + k];
          if (x == y)
            return;
          if (x > y)
            swap(x, y), sign = -sign;
        }
      ts[i] = {w[3 * i], w[3 * i + 1], w[3 * i + 2]};
    }
    for (int j = 1; j < L; j++)
      for (int i = j; i > 0 && ts[i] < ts[i - 1]; --i)
        swap(ts[i], ts[i - 1]);
    for (int i = 0; i < L; ++i)
      for (int j = 0; j < 3; j++)
        w[3 * i + j] = ts[i][j];
    sort(w.begin() + 3 * L, w.begin() + r);
    terms[w] += sign;
  }
  void rec(int id, int offset, int sign) {
    if (id == int(block.size())) {
      take(sign);
      return;
    }
    int h = block[id];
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
        for (int k = 0; k < i; ++k)
          if (groups[k] == groups[i] && groups[i] != -1) {
            if (labels[k] == b || (k >= offset && labels[k] > b)) {
              ok = false;
              break;
            }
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
    int k = !rel;
    for (int i = 0; i < (rel ? 17 : 16); i++) {
      if (wordlen[i] == 1 && i < 3 * (rel ? 5 : 4))
        groups[idx[k]] = i / 3;
      if (wordlen[i] > 1)
        groups[idx[k + wordlen[i] - 1]] = groups[idx[k + wordlen[i] - 2]] =
            i + 5;
      k += wordlen[i];
    }
    rec(0, 0, 1);
    V v{};
    for (auto &[x, m] : terms)
      if (m) {
        auto &u = evaluate(x, rel);
        for (int j = 0; j < rows; j++)
          v[j] = md(v[j] + 1LL * m * u[j]);
      }
    return v;
  }
};
int main() {
  string shape;
  int m, r, blocks_n = 0, acts = 0, desc = 0;
  while (cin >> n >> shape >> m >> r) {
    assert((n >= 20 && n <= 22) && m >= 0 && r > 0 && m + r + 3 <= M);
    rows = m + r + 3;
    cachev.clear();
    vals.clear();
    blocks.clear();
    wedges.clear();
    vector<V> piv(rows);
    Test t(shape);
    for (int mode = 0; mode < 2; mode++) {
      int target = mode ? r : m;
      t.rel = mode;
      for (int col = 0; col < target; col++) {
        string s;
        cin >> s;
        t.read(s);
        V v = t.run();
        bool accepted = false;
        for (int i = 0; i < rows; i++)
          if (v[i]) {
            if (piv[i][i]) {
              int z = v[i];
              for (int j = i; j < rows; j++)
                v[j] = md(v[j] - z * piv[i][j]);
            } else {
              int z = inv(v[i]);
              for (int j = i; j < rows; ++j)
                piv[i][j] = md(v[j] * z);
              accepted = true;
              break;
            }
          }
        assert(accepted);
        if (cachev.size() > 15000)
          cachev.clear();
        if (blocks.size() > 12000)
          blocks.clear();
      }
    }
    blocks_n++;
    acts += m;
    desc += r;
  }
  assert(cin.eof());
  cout << "mixed columns: " << blocks_n << " shapes, " << acts << " actions, "
       << desc << " relations" << endl;
}

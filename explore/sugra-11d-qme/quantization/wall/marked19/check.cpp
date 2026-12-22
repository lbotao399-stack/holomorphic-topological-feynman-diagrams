// Lie substitutions in two nineteen-letter relations. C++17.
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
constexpr int p = 1009, M = 500;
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
  return mix(w + (uint64_t(3 * h + k + 1) << 24)) % p;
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

constexpr int R = 19;
int n3, n2;
int extra = 0;
bool addB = false, addD = false;
using K = array<int, R>;
using Tri = array<int, 3>;
map<pair<int, int>, V> wedges;
int active = 0;
void evalBracket(int a, int b, int prefix, int shift, int sgn, V &target) {
  if (a < 16) {
    auto &f = val(prefix | (((b << 4) | a) << shift))[active];
    for (int h = 0; h < rows; h++)
      target[h] += sgn * f[h];
    return;
  }
  int x = a & 15;
  evalBracket(a >> 4, b, prefix | (x << shift), shift + 4, sgn, target);
  evalBracket(a >> 4, (b << 4) | x, prefix, shift, -sgn, target);
}
const V &wedge(int a, int b) {
  auto [it, newly] = wedges.try_emplace({active ? -a : a, b});
  if (newly)
    evalBracket(a, b, 0, 0, 1, it->second);
  return it->second;
}
// Highest component of the bracket from 12,6,1 into 11,5,2.
struct Poly {
  int a[6][3]{};
  Poly(int n = 0) { a[0][0] = n; }

  Poly operator+(const Poly &y) const {
    Poly z;
    for (int i = 0; i < 6; i++)
      for (int k = 0; k < 3; k++)
        z.a[i][k] = a[i][k] + y.a[i][k];
    return z;
  }
  Poly operator-(const Poly &y) const {
    Poly z;
    for (int i = 0; i < 6; i++)
      for (int k = 0; k < 3; k++)
        z.a[i][k] = a[i][k] - y.a[i][k];
    return z;
  }
  Poly operator*(int n) const {
    Poly z;
    for (int i = 0; i < 6; i++)
      for (int k = 0; k < 3; k++)
        z.a[i][k] = md(1LL * a[i][k] * n);
    return z;
  }
  Poly operator*(const Poly &y) const {
    Poly z;
    for (int i = 0; i < 3; i++)
      for (int j = 0; j + i < 3; j++) {
        auto m = [&](int l, int r) { return a[l][i] * y.a[r][j]; };
        z.a[0][i + j] += m(0, 0);
        z.a[1][i + j] += m(0, 1) + m(1, 0);
        z.a[2][i + j] += m(0, 2) + m(1, 1) + m(2, 0);
        z.a[3][i + j] += m(0, 3) + m(3, 0);
        z.a[4][i + j] += m(0, 4) + m(4, 0) + m(1, 3) + m(3, 1);
        z.a[5][i + j] += m(0, 5) + m(3, 3) + m(5, 0);
      }
    for (auto &b : z.a)
      for (int &x : b)
        x = md(x);
    return z;
  }
};
using PV = array<Poly, 3>;
PV shifted(const A &a, int h) {
  Poly x(a[0][h]), y(a[1][h]), z(a[2][h]);
  x.a[1][0] = a[1][h];
  x.a[3][0] = a[2][h];
  y.a[0][1] = a[2][h];
  return {x, y, z};
}
PV det2(const PV &x, const PV &y) {
  return {x[1] * y[2] - x[2] * y[1], x[2] * y[0] - x[0] * y[2],
          x[0] * y[1] - x[1] * y[0]};
}
int proj(PV &g, PV &w) {
  auto d00 = g[0] * w[0], d11 = g[1] * w[1], d22 = g[2] * w[2];
  auto d01 = g[0] * w[1] + g[1] * w[0], d02 = g[0] * w[2] + g[2] * w[0],
       d12 = g[1] * w[2] + g[2] * w[1];
  return md(20 * d00.a[5][0] - 4 * d00.a[4][1] + 2 * d00.a[2][2] +
            26 * d01.a[3][1] - 13 * d01.a[1][2] - 156 * d02.a[3][0] +
            39 * d02.a[1][1] + 156 * d11.a[0][2] - 468 * d12.a[0][1] +
            2340 * d22.a[0][0]);
}
map<pair<int, int>, A> bothwedges;
const A &fullwedge(int x, int y) {
  auto [it, fresh] = bothwedges.try_emplace({x, y});
  if (fresh) {
    for (active = 0; active < 3; active++) {
      evalBracket(x, y, 0, 0, 1, it->second[active]);
      for (int h = 0; h < rows; h++)
        it->second[active][h] = md(it->second[active][h]);
    }
    active = 0;
  }
  return it->second;
}

void project(const K &w, V &out) {

  array<const A *, 19> a;
  array<array<const A *, 19>, 19> brackets{};
  for (int k = 0; k < R; k++) {
    a[k] = &val(w[k]);
    for (int l = k + 1; l < R; l++)
      if (w[k] != w[l])
        brackets[k][l] = &fullwedge(w[k], w[l]);
  }
  int pos[20] = {0, 3, 5, 7, 9, 11, 13, 14, 15, 16, 17, 18, 19};
  for (int h = 0; h < rows; h++) {
    PV x[19], g[19];
    Poly f[12], pre[13], post[13];
    for (int k = 0; k < R; k++)
      x[k] = shifted(*a[k], h);
    for (int k = 0; k < 3; k++)
      g[k] = det2(x[(k + 1) % 3], x[(k + 2) % 3]);
    f[0] = x[0][0] * g[0][0] + x[0][1] * g[0][1] + x[0][2] * g[0][2];
    for (int k = 1; k < 6; k++) {
      int i = pos[k], j = i + 1;
      g[i] = {x[j][1], Poly() - x[j][0], 0};
      g[j] = {Poly() - x[i][1], x[i][0], 0};
      f[k] = x[i][0] * x[j][1] - x[i][1] * x[j][0];
    }
    for (int k = 6; k < 12; k++) {
      f[k] = x[pos[k]][0];
      g[pos[k]] = {1, 0, 0};
    }
    pre[0] = post[12] = 1;
    for (int k = 0; k < 12; k++)
      pre[k + 1] = pre[k] * f[k];
    for (int k = 11; k >= 0; k--)
      post[k] = post[k + 1] * f[k];
    int result = 0;
    for (int k = 0; k < 12; k++) {
      Poly left = pre[k];
      for (int l = k; l < 12; l++) {
        if (k == l && k >= 6)
          continue;
        Poly u = left * post[l + 1];
        for (int i = pos[k]; i < pos[k + 1]; i++)
          for (int j = max(i + 1, pos[l]); j < pos[l + 1]; j++)
            if (brackets[i][j]) {
              PV m;
              if (k != l)
                m = det2(g[i], g[j]);
              else if (k)
                m = {0, 0, 2};
              else {
                int sign = (j - i == 1) ? 2 : -2;
                m = x[3 - i - j];
                for (auto &r : m)
                  r = r * sign;
              }
              for (auto &r : m)
                r = r * u;
              auto b = shifted(*brackets[i][j], h);
              result += proj(m, b);
            }
        if (k != l)
          left = left * f[l];
      }
    }
    out[h] = md(out[h] + result);
  }
}

struct Minor {
  V det{};
  array<V, 3> b{}, c{};
};
map<Tri, Minor> minors;
const Minor &get(Tri t) {
  auto [it, newly] = minors.try_emplace(t);
  if (!newly)
    return it->second;
  auto &r = it->second;
  if (!t[2]) {
    auto &x = val(t[0]), &y = val(t[1]);
    for (int h = 0; h < rows; h++) {
      r.det[h] = md(x[0][h] * y[1][h] - x[1][h] * y[0][h]);
      r.b[0][h] = -y[0][h];
      r.b[1][h] = x[0][h];
    }
  } else {
    for (int j = 0; j < 3; j++) {
      auto &x = val(t[j]), &y = val(t[(j + 1) % 3]), &z = val(t[(j + 2) % 3]);
      for (int h = 0; h < rows; h++) {
        r.det[h] =
            md(r.det[h] + x[0][h] * (y[1][h] * z[2][h] - y[2][h] * z[1][h]));
        r.b[j][h] = md(y[2][h] * z[0][h] - y[0][h] * z[2][h]);
        r.c[j][h] = md(y[0][h] * z[1][h] - y[1][h] * z[0][h]);
      }
    }
  }
  return r;
}
map<K, V> values;
const V &eval(K w, bool rel) {
  auto [it, fresh] = values.try_emplace(w);
  if (!fresh)
    return it->second;
  V &ans = it->second;
  int nt = rel ? n3 : n3 - 1, np = n2 + extra, len = nt + np,
      n0 = 3 * nt + 2 * np;
  Tri t[6]{};
  const Minor *d[6];
  int off = 0;
  for (int i = 0; i < len; i++) {
    int z = i < nt ? 3 : 2;
    for (int j = 0; j < z; j++)
      t[i][j] = w[off++];
    d[i] = &get(t[i]);
  }
  if (rel && nt == 3) {
    active = 0;
    for (int i = 0; i < len; i++)
      for (int j = 0; j < nt; j++) {
        V r{};
        if (i == j) {
          for (int k = 0; k < 3; k++) {
            auto &a = val(t[i][k])[0],
                 &bc = wedge(t[i][(k + 1) % 3], t[i][(k + 2) % 3]);
            for (int h = 0; h < rows; h++)
              r[h] += 2 * a[h] * bc[h];
          }
        } else {
          for (int k = 0; k < (i < nt ? 3 : 2); k++)
            for (int l = 0; l < 3; l++) {
              auto &bc = wedge(t[i][k], t[j][l]);
              for (int h = 0; h < rows; h++)
                r[h] += md(1LL * d[i]->b[k][h] * d[j]->c[l][h] * bc[h]);
            }
        }
        for (int h = 0; h < rows; h++)
          r[h] = md(r[h]);
        for (int k = 0; k < len; k++)
          if (k != i && k != j)
            for (int h = 0; h < rows; h++)
              r[h] = md(r[h] * d[k]->det[h]);
        for (int h = 0; h < rows; h++)
          ans[h] += r[h];
      }
    for (int k = n0; k < R; k++) {
      auto &a = val(w[k])[0];
      for (int h = 0; h < rows; h++)
        ans[h] = md(ans[h] * a[h]);
    }
  } else if (rel) {
    assert(nt == 1 && np == 5);
    V base{};
    for (int i = 0; i < len; i++) {
      V r{}, z{};
      if (i == 0) {
        for (int k = 0; k < 3; k++) {
          auto &a = val(t[i][k]);
          active = 0;
          auto &bc = wedge(t[i][(k + 1) % 3], t[i][(k + 2) % 3]);
          active = 1;
          auto &db = wedge(t[i][(k + 1) % 3], t[i][(k + 2) % 3]);
          for (int h = 0; h < rows; h++) {
            r[h] += 2 * a[0][h] * bc[h];
            z[h] += 2 * (7 * a[0][h] * db[h] - a[1][h] * bc[h]);
          }
        }
      } else {
        for (int k = 0; k < 2; k++)
          for (int l = 0; l < 3; l++) {
            active = 0;
            auto &bc = wedge(t[i][k], t[0][l]);
            active = 1;
            auto &db = wedge(t[i][k], t[0][l]);
            auto &df = val(t[i][1 - k])[1];
            int sign = k == 0 ? -1 : 1;
            for (int h = 0; h < rows; h++) {
              r[h] += md(1LL * d[i]->b[k][h] * d[0]->c[l][h] * bc[h]);
              z[h] += md(1LL * d[0]->c[l][h] *
                         (7LL * d[i]->b[k][h] * db[h] - sign * df[h] * bc[h]));
            }
          }
      }
      for (int h = 0; h < rows; h++) {
        r[h] = md(r[h]);
        z[h] = md(z[h]);
      }
      for (int k = 1; k < len; k++)
        if (k != i)
          for (int h = 0; h < rows; h++) {
            r[h] = md(r[h] * d[k]->det[h]);
            z[h] = md(z[h] * d[k]->det[h]);
          }
      for (int h = 0; h < rows; h++) {
        base[h] += r[h];
        ans[h] += z[h];
      }
    }
    for (int k = n0; k < R; k++) {
      auto &a = val(w[k]);
      for (int h = 0; h < rows; h++) {
        ans[h] = md(ans[h] * a[0][h] - base[h] * a[1][h]);
        base[h] = md(base[h] * a[0][h]);
      }
    }
    if (addD)
      for (int h = 0; h < rows; h++)
        ans[h] = md(ans[h] + base[h]);
    if (addB)
      project(w, ans);
  } else {
    int z = w[R - 1];
    V product;
    product.fill(1);
    for (int i = 0; i < len; i++) {
      V r{};
      for (int j = 0; j < (i < nt ? 3 : 2); j++) {
        auto u = t[i];
        u[j] = (u[j] << 4) | z;
        auto &a = get(u).det;
        for (int h = 0; h < rows; h++)
          r[h] += a[h];
      }
      for (int h = 0; h < rows; h++) {
        ans[h] = md(ans[h] * d[i]->det[h] + product[h] * r[h]);
        product[h] = md(product[h] * d[i]->det[h]);
      }
    }
    for (int k = n0; k < R - 1; k++) {
      auto &a = val(w[k])[0], &v = val((w[k] << 4) | z)[0];
      for (int h = 0; h < rows; h++) {
        ans[h] = md(ans[h] * a[h] + product[h] * v[h]);
        product[h] = md(product[h] * a[h]);
      }
    }
  }
  return ans;
}

int nd(char c) { return c <= '9' ? c - '0' : c - 'a' + 10; }
struct Test {
  using I = array<int, 22>;
  I idx{}, labels{}, groups{}, lens{};
  vector<int> height;
  map<K, int> terms;
  int nt, np, n0, r;
  bool rel;
  Test(string s, bool relation) : rel(relation) {
    nt = n3 - !rel;
    np = n2 + extra;
    n0 = 3 * nt + 2 * np;
    r = R - !rel;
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
    if (!rel)
      w[R - 1] = labels[idx[k++]];
    for (int i = 0; i < r; i++) {
      int d = lens[i], v = 0;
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
    array<Tri, 6> ts{};
    int off = 0;
    for (int i = 0; i < nt + np; i++) {
      int l = i < nt ? 3 : 2;
      for (int j = 0; j < l; j++) {
        for (int jj = j + 1; jj < l; jj++) {
          int &x = w[off + j], &y = w[off + jj];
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
    int k = !rel;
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
        auto &u = eval(x, rel);
        for (int j = 0; j < rows; j++)
          v[j] = md(v[j] + 1LL * m * u[j]);
      }
    return v;
  }

  void read(const string &line) {
    assert(int(line.size()) == r + 1 + n && line[r] == '/');
    for (int j = 0; j < r; j++) {
      lens[j] = nd(line[j]);
      assert(lens[j] >= 1 && lens[j] <= 4);
    }
    assert(accumulate(lens.begin(), lens.begin() + r, 0) == n - !rel);
    for (int j = 0; j < n; j++)
      idx[j] = nd(line[r + 1 + j]);
    auto q = idx;
    sort(q.begin(), q.begin() + n);
    for (int j = 0; j < n; j++)
      assert(q[j] == j);
  }
};

void initial() {
  rows = 1;
  for (int i = 1; i <= 3; i++) {
    vals[i][i - 1][0] = 1;
    for (int j = 1; j <= 3; j++)
      vals[(j << 4) | i] = {};
  }
  vals[0x21][2][0] = 1;
  vals[0x12][2][0] = -1;
  K coeff = {1, 2, 3, 1, 2, 1, 2, 1, 2, 1, 2, 1, 2, 1, 1, 1, 1, 1, 1};
  V v{};
  project(coeff, v);
  assert(v[0]);
  cout << "Initial 12,6,1 to 11,5,2 projection " << v[0] << endl;
  vals[0x21][2][0] = 0;
  vals[0x12][2][0] = 0;
  vals[0x32][0][0] = 1;
  vals[0x23][0][0] = -1;
  n3 = 1;
  n2 = 5;
  addD = false;
  addB = false;
  int z = eval(coeff, true)[0];
  values.clear();
  addD = true;
  int d = md(eval(coeff, true)[0] - z);
  assert(d);
  cout << "Initial 12,6,1 to 13,5 projection " << d << endl;
}
int main() {
  initial();
  string shape, mask;
  int count[5], records = 0, actors = 0, images = 0;
  while (cin >> n >> shape >> mask) {
    rows = 5;
    for (int i = 0; i < 5; i++) {
      cin >> count[i];
      assert(count[i] >= 0);
      rows += count[i];
    }
    assert(rows < M && 19 <= n && n <= 22);
    vals.clear();
    minors.clear();
    wedges.clear();
    bothwedges.clear();
    vector<V> piv(rows);
    for (int mode = 0; mode < 5; mode++) {
      values.clear();
      extra = mode == 1;
      addD = mask == "DC" || mask == "DCB";
      addB = mask == "DCB";
      n3 = mode == 2 || mode == 3 ? 3 : 1;
      n2 = 6 - n3;
      Test t(shape, mode >= 3);
      for (int col = 0; col < count[mode]; col++) {
        string s;
        cin >> s;
        t.read(s);
        V v = t.run();
        bool accepted = false;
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
              accepted = true;
              break;
            }
          }
        assert(accepted);
        if (values.size() > 24000)
          values.clear();
        if (minors.size() > 7500)
          minors.clear();
      }
      if (mode < 3)
        actors += count[mode];
      else
        images += count[mode];
    }
    records++;
  }
  assert(cin.eof());
  cout << "Joint ranks: " << records << " blocks, " << actors << " action and "
       << images << " relation columns" << endl;
}

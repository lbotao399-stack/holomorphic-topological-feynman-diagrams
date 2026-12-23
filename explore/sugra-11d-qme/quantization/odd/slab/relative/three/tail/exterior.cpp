#include "columns.hpp"
using Eight = array<Wave, 8>;
int parity(const Row &v) {
  int a = 1;
  for (int i = 0; i < int(v.size()); i++)
    for (int j = 0; j < i; j++)
      if (v[i] < v[j])
        a = -a;
  return a;
}
int minor3(const array<array<int, 3>, 3> &a) {
  int v = 0;
  for (int i = 0; i < 3; i++)
    v += a[0][i] * (a[1][(i + 1) % 3] * a[2][(i + 2) % 3] -
                    a[1][(i + 2) % 3] * a[2][(i + 1) % 3]);
  return md(v);
}
struct Evaluation {
  int vol[256]{}, triple[256]{}, marked[256]{};
  Evaluation(const Eight &w) {
    int vals[8][3];
    for (int i = 0; i < 8; i++)
      for (int j = 0; j < 3; j++)
        vals[i][j] = dot(w[i].p, w[j].u);
    vol[0] = 1;
    for (int a = 1; a < 256; a++) {
      int count = __builtin_popcount(a);
      if (count > 5)
        continue;
      int j = 0, t = 0;
      for (int x = a; x; x &= x - 1) {
        int h = __builtin_ctz(x);
        t += sign(j++ + count + 1) * vol[a ^ (1 << h)] * w[h].p[count - 1];
      }
      vol[a] = md(t);
      if (count != 3)
        continue;
      array<array<int, 3>, 3> mat{};
      int m = 0;
      for (int x = a; x; x &= x - 1)
        copy_n(vals[__builtin_ctz(x)], 3, mat[m++].begin());
      triple[a] = minor3(mat);
      if (a & 7)
        continue;
      m = 0;
      t = 1;
      for (int i = 3; i < 8; i++) {
        auto &v = w[i].u;
        if (a & (1 << i))
          mat[m++] = {v[4], v[3], v[2]};
        else
          t = md(t * v[4]);
      }
      marked[a] = md(t * minor3(mat));
    }
  }
};
struct Mono {
  array<Byte, 6> terms;
  int f;
  auto operator<=>(const Mono &) const = default;
};
using Input = vector<Mono>;
int value(const Evaluation &e, const Input &f) {
  int n = 0;
  assert(f.size() <= 6 * 120);
  for (const auto &t : f) {
    auto &a = t.terms;
    int m = e.marked[a[5]];
    if (!m)
      continue;
    int v = e.vol[a[0]] * e.vol[a[1]] * e.vol[a[2]] * e.vol[a[3]];
    n += md(v) * m * e.triple[a[4]] * t.f;
  }
  return md(n);
}
struct Basis6 {
  Row x;
  int pos = 0;
  vector<Row> permutations;
  vector<Input> cols;
  set<uint64_t> seen;
  Basis6(Row key) : x(key) {
    Row v(8);
    iota(v.begin(), v.end(), 0);
    auto f = [&](auto &&g, int i) -> void {
      if (i == 8) {
        permutations.push_back(v);
        return;
      }
      int end = i + 1;
      while (end < 8 && end != 3 && x[end] == x[i])
        end++;
      do {
        g(g, end);
      } while (next_permutation(v.begin() + i, v.begin() + end));
    };
    f(f, 0);
  }
  Input produce() {
    Row tags(8), m(6, 0), cap{5, 5, 5, 5, 3};
    iota(tags.begin(), tags.end(), 0);
    for (int i = 7; i > 0; i--)
      swap(tags[i], tags[gen() % (i + 1)]);
    if (gen() % 3)
      stable_sort(tags.begin(), tags.end(),
                  [&](int i, int j) { return x[i] > x[j]; });
    for (int i : tags)
      for (int n = x[i] + 1; n; n--) {
        int opts[24], w = 0;
        for (int j = 0; j < 5; j++)
          if (!(m[j] & (1 << i)))
            for (int k = 0; k < cap[j]; k++)
              opts[w++] = j;
        if (!w)
          return {};
        int j = opts[gen() % w];
        m[j] |= 1 << i;
        cap[j]--;
      }
    while (__builtin_popcount(m[5]) < 3)
      m[5] |= 1 << (3 + gen() % 5);
    map<array<Byte, 6>, int> raw;
    for (auto &p : permutations) {
      array<Byte, 6> a{};
      int sg = parity(p) *
               sign(int(p[0] > p[1]) + int(p[0] > p[2]) + int(p[1] > p[2]));
      for (int i = 0; i < 6; i++) {
        int bits = m[i];
        while (bits) {
          int j = p[__builtin_ctz(bits)];
          sg *= sign(__builtin_popcount(a[i] >> (1 + j)));
          a[i] |= 1 << j;
          bits &= bits - 1;
        }
      }
      sort(a.begin(), a.begin() + 4);
      raw[a] += sg;
    }
    Input c;
    int f = 0;
    uint64_t id = 0;
    for (auto &[a, b] : raw)
      if (md(b)) {
        if (!f)
          f = inv(md(b));
        c.push_back({a, md(b * f)});
        for (int j : a)
          id = id * 1000003 + j;
        id = id * 1000003 + c.back().f;
      }
    if (!seen.insert(id).second)
      return {};
    return c;
  }
  void build(int n) {
    vector<Evaluation> tests;
    for (int j = 0; j < n + 24; j++) {
      Eight w{};
      for (auto &v : w) {
        for (int i = 0; i < 5; i++) {
          v.u[i] = gen() % P;
          v.p[i] = gen() % P;
        }
      }
      tests.emplace_back(w);
    }
    int r = 0;
    while (int(cols.size()) < n && r++ < 9) {
      int wanted = max(n + 25, int(cols.size()) + 2 * (n - int(cols.size())));
      for (int j = 0; int(cols.size()) < wanted && j < 3000 * n; j++) {
        auto t = produce();
        if (!t.empty())
          cols.push_back(std::move(t));
      }
      Matrix a(tests.size(), cols.size());
      for (int i = 0; i < a.rows(); i++)
        for (int j = 0; j < a.n; j++)
          a.a[i][j] = value(tests[i], cols[j]);
      auto pivot = a.rank();
      vector<Input> keep;
      for (int j : pivot)
        keep.push_back(std::move(cols[j]));
      cols = std::move(keep);
      assert(int(cols.size()) <= n);
    }
    cerr << "basis ";
    for (int a : x)
      cerr << a;
    cerr << " " << cols.size() << "/" << n << " " << timer() << endl;
  }
};
map<Row, Basis6> data6;
int init() {
  ifstream in("dims6");
  int k, h, n;
  string x, y;
  int count = 0;
  while (in >> k >> h >> x >> y >> n) {
    Row a;
    for (char c : x + y)
      a.push_back(c - '0');
    auto &b = data6.try_emplace(a, a).first->second;
    b.pos = count;
    b.build(n);
    count += b.cols.size();
  }
  assert(in.eof() && count);
  return count;
}
Waves probe() {
  Waves w{};
  Row marks{2, 3, 4, 4, 4, 2 + int(gen() % 3)};
  for (int j = 5; j > 0; j--)
    swap(marks[j], marks[gen() % (j + 1)]);
  for (int i = 0; i < 9; i++) {
    auto &v = w[i];
    for (int j = 0; j < 5; j++)
      v.p[j] = gen() % P;
    if (!v.p[0] && !v.p[1])
      v.p[0] = 1;
    if (i < 3) {
      v.u = {v.p[1], md(-v.p[0]), 0, 0, 0};
    } else {
      v.u[marks[i - 3]] = 1;
      int j = v.p[0] ? 0 : 1;
      v.u[j] = md(-v.p[marks[i - 3]] * inv(v.p[j]));
    }
    assert(!dot(v.p, v.u));
  }
  return w;
}
int power(int v, int n) {
  int r = 1;
  while (n--)
    r = md(r * v);
  return r;
}
void test(const Row &x, const Waves &w, span<Byte> out) {
  for (int i = 0; i < 3; i++)
    for (int j = i + 1; j < 9; j++) {
      Row rest{j};
      for (int h = 0; h < 9; h++)
        if (h != i && h != j)
          rest.push_back(h);
      auto rank = [&](int t) { return x[t] + (t == j ? x[i] : 0); };
      for (int active = 3; active < 9; active++) {
        Row key, order(8);
        iota(order.begin(), order.end(), 0);
        stable_sort(order.begin(), order.end(), [&](int r, int s) {
          auto a = [&](int p) {
            int t = rest[p];
            return pair(t >= 3 && t != active, rank(t));
          };
          return a(r) < a(s);
        });
        for (int t : order)
          key.push_back(rank(rest[t]));
        auto it = data6.find(key);
        if (it == data6.end())
          continue;
        Eight v;
        int count = 1;
        while (count <= 1 + max(x[i], x[j]))
          count *= 2;
        assert(count <= 16);
        int f = 0;
        for (int l = 0; l < 8; l++) {
          v[l] = w[rest[order[l]]];
          if (order[l] == 0)
            f = l;
        }
        auto &b = it->second;
        int e = sign(i + j) * parity(order);
        for (int t = 0; t < count; t++) {
          int z = power(3, t * 16 / count);
          v[f].p = lin(w[i].p, w[j].p, z);
          v[f].u = lin(w[j].u, w[i].u, dot(w[j].p, w[i].u),
                       -z * dot(w[i].p, w[j].u));
          int scalar = md(e * inv(count) * power(inv(z), 1 + x[i]));
          Evaluation val(v);
          for (int l = 0; l < int(b.cols.size()); l++) {
            auto &d = out[b.pos + l];
            d = md(d + scalar * value(val, b.cols[l]));
          }
        }
      }
    }
}
set<Row> profiles() {
  set<Row> ok;
  for (auto &[x, b] : data6)
    for (int j = 0; j < 8; j++)
      for (int i = 1; i < x[j]; i++) {
        Row v = x;
        v[j] -= i;
        v.insert(v.begin(), i);
        for (int t = 1; t < 4; t++) {
          Row z = v;
          swap(z[t], z[3]);
          sort(z.begin(), z.begin() + 3);
          sort(z.begin() + 3, z.end());
          ok.insert(z);
        }
      }
  return ok;
}
#include "direct.hpp"
int main(int argc, char **argv) {
  int n = init(), m = argc > 1 ? atoi(argv[1]) : 10000;
  if (argc == 2 && string(argv[1]) == "--check") {
    cross_check(n);
    return 0;
  }
  assert(m > 0);
  auto labels = profiles();
  cerr << "rank matrix " << m << "x" << n << " groups " << labels.size()
       << endl;
  Matrix a(m, n);
  for (int i = 0; i < m; i++) {
    auto k = labels.begin();
    advance(k, gen() % labels.size());
    test(*k, probe(), a.a[i]);
    if (!(i % 500))
      cerr << "row " << i << " " << timer() << endl;
  }
  cout << "three extra at six active slots " << m << " " << n << " rank "
       << a.rank().size() << endl;
}

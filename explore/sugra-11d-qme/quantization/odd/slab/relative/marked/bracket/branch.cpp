#include <algorithm>
#include <array>
#include <cassert>
#include <fstream>
#include <iostream>
#include <map>
#include <numeric>
#include <vector>
using namespace std;
constexpr int P = 100000193, N = 19;
inline int mod(long long v) {
  v %= P;
  return v < 0 ? v + P : v;
}
int power(int x, int n) {
  int t = 1;
  for (; n; n >>= 1, x = mod(1LL * x * x))
    if (n & 1)
      t = mod(1LL * t * x);
  return t;
}
int inv(int x) {
  assert(x);
  return power(x, P - 2);
}
using Shape = array<int, 5>;
using Map = map<Shape, int>;
struct Poly {
  int c = 0;
  Poly(int n = 0) : c(mod(n)) {}
  Poly operator+(Poly b) const { return Poly(mod(c + b.c)); }
  Poly operator*(Poly b) const { return Poly(mod(1LL * c * b.c)); }
};
template <class F> void JT(Shape x, F f) {
  Shape a{0, 1, 2, 3, 4};
  do {
    int sg = 1;
    Shape d;
    for (int i = 0; i < 5; i++) {
      d[i] = x[i] + a[i] - i;
      for (int j = 0; j < i; j++)
        if (a[i] < a[j])
          sg = -sg;
    }
    if (*min_element(d.begin(), d.end()) >= 0)
      f(d, sg);
  } while (next_permutation(a.begin(), a.end()));
}
const Map &mul(Shape p, Shape q) {
  static map<pair<Shape, Shape>, Map> memo;
  auto [it, fresh] = memo.try_emplace({p, q});
  auto &out = it->second;
  if (fresh) {
    JT(q, [&](Shape d, int sg) {
      Map c{{p, sg}};
      for (int n : d)
        if (n) {
          Map f;
          for (auto &[s, m] : c) {
            for (int a = s[1]; a <= s[0] && a - s[1] <= n; a++)
              for (int b = s[2]; b <= s[1] && a - s[1] + b - s[2] <= n; b++)
                for (int e = s[3];
                     e <= s[2] && a - s[1] + b - s[2] + e - s[3] <= n; e++)
                  for (int j = s[4];
                       j <= s[3] &&
                       a - s[1] + b - s[2] + e - s[3] + j - s[4] <= n;
                       j++)
                    f[{accumulate(s.begin(), s.end(), n) - a - b - e - j, a, b,
                       e, j}] += m;
          }
          c = std::move(f);
        }
      for (auto &[s, m] : c)
        out[s] += m;
    });
    erase_if(out, [](auto &p) {
      assert(p.second >= 0);
      return !p.second;
    });
  }
  return out;
}
struct Key {
  Shape w;
  string u, v, y;
  auto operator<=>(Key const &) const = default;
};
struct Basis {
  int d, r, h, num;
  string x, y;
  map<array<string, 3>, int> out;
};
vector<pair<int, int>> group(string x) {
  vector<pair<int, int>> out;
  for (char a : x)
    if (a != '-') {
      int t = a >= 'A' ? a - 'A' + 10 : a - '0';
      if (out.empty() || out.back().first != t)
        out.emplace_back(t, 1);
      else
        out.back().second++;
    }
  return out;
}
using Access = map<Key, Poly>;
Shape base{};
struct Weyl {
  int H[18][32]{}, E[6]{}, Hd[32]{}, den = 1;
  Poly k;
  Poly el[18][18], sy[18][18];
  map<pair<int, int>, vector<pair<Shape, Poly>>> terms;
  map<string, Access> charts;
  map<Shape, int> final;
  Weyl(Shape z) {
    for (int t = 1; t < 18; t++) {
      H[t][0] = 1;
      for (int a : z) {
        int x = power(11716541, a * t);
        for (int d = 1; d < 32; d++)
          H[t][d] = mod(H[t][d] + 1LL * x * H[t][d - 1]);
      }
    }
    E[0] = Hd[0] = 1;
    for (int a : z) {
      int w = power(11716541, 19 - a);
      for (int i = 5; i >= 1; i--)
        E[i] = mod(E[i] + 1LL * w * E[i - 1]);
      for (int i = 1; i < 32; i++)
        Hd[i] = mod(Hd[i] + 1LL * w * Hd[i - 1]);
      for (int b : z)
        if (b != a)
          den = mod(1LL * den * (1 - power(11716541, 19 + a - b)));
    }
    k = den;
    for (int a = 0; a < 18; a++) {
      el[a][0] = sy[a][0] = 1;
      for (int m = 1; m < 17; m++) {
        for (int t = 1; t <= m; t++) {
          Poly p;
          p = H[t][a];
          el[a][m] = el[a][m] + p * el[a][m - t] * (t % 2 ? 1 : -1);
          sy[a][m] = sy[a][m] + p * sy[a][m - t];
        }
        el[a][m] = el[a][m] * inv(m);
        sy[a][m] = sy[a][m] * inv(m);
      }
    }
  }
  int factor(Shape p) {
    auto [it, fresh] = final.try_emplace(p);
    if (fresh)
      JT(p, [&](Shape d, int sg) {
        long long v = sg;
        for (int t : d)
          v = mod(v * Hd[t]);
        it->second = mod(it->second + v);
      });
    return it->second;
  }
  auto &slot(int a, int m) {
    auto [it, fresh] = terms.try_emplace({a, m});
    auto &out = it->second;
    if (fresh)
      for (int b = 0; b <= m; b++)
        for (int c = 0; c <= b && b + c <= m; c++)
          for (int d = 0; d <= c && b + c + d <= m; d++)
            for (int e = 0; e <= d && b + c + d + e <= m; e++) {
              for (int l = 0; l <= e && b + c + d + e + l <= m; l++) {
                int rem = m - b - c - d - e - l;
                Shape p{b, c, d, e, l};
                Poly v;
                JT(p, [&](Shape x, int sg) {
                  Poly t = sg;
                  for (int i : x)
                    t = t * el[a + 1][i];
                  v = v + t;
                });
                out.emplace_back(p, v * sy[a][rem] * (rem % 2 ? -1 : 1));
              }
            }
    return out;
  }
  Access &chart(const string &x) {
    auto [it, fresh] = charts.try_emplace(x);
    auto &out = it->second;
    if (fresh) {
      if (x.empty()) {
        out[{base, "", "", ""}] = 1;
        return out;
      }
      auto [a, m] = group(x).back();
      const Access &prev = chart(x.substr(0, x.size() - m));
      for (auto &[key, v] : prev)
        for (auto &[p, c] : slot(a, m)) {
          auto prod = v * c;
          for (auto &[w, n] : mul(key.w, p)) {
            Key nkey{w, key.u + string(w[2] - key.w[2], x.back()),
                     key.v + string(w[3] - key.w[3], x.back()),
                     key.y + string(w[4] - key.w[4], x.back())};
            auto &target = out[nkey];
            target = target + prod * n;
          }
        }
    }
    return out;
  }
  void add(Basis &b) {
    Poly p = k;
    for (auto [a, m] : group(b.y))
      p = p * el[a + 1][m];
    for (auto &[q, t] : chart(b.x)) {
      int v = mod(1LL * (p * t).c * factor(q.w));
      auto &x = b.out[{q.u, q.v, q.y}];
      x = mod(x + v);
    }
  }
};
int main(int argc, char **argv) {
  assert(argc == 2);
  vector<Basis> test;
  base[0] = (atoi(argv[1]) == 4);
  ifstream f(string("d") + argv[1]);
  Basis l;
  while (f >> l.d >> l.r >> l.h >> l.x >> l.y >> l.num)
    test.push_back(l);
  assert(!test.empty());
  int count = 0;
  for (int a = 0; a < N; a++)
    for (int b = a + 1; b < N; b++)
      for (int c = b + 1; c < N; c++)
        for (int d = c + 1; d < N; d++) {
          int e = mod(0);
          e = (N - (a + b + c + d) % N) % N;
          if (e <= d)
            continue;
          Weyl w({a, b, c, d, e});
          for (auto &b : test)
            w.add(b);
          if (++count % 20 == 1)
            cerr << "orbit " << count << endl;
        }
  assert(count == 612);
  int norm = inv(N * N * N * N);
  int bad = 0, neg = 0;
  for (auto &b : test) {
    int sum = 0;
    for (auto &[tags, num] : b.out) {
      int v = mod(1LL * num * norm);
      if (v > P / 2)
        v -= P;
      if (!v)
        continue;
      sum += v;
      if (v < 0)
        neg++;
      auto [u, z, y] = tags;
      auto x = b.x;
      for (char c : u + z + y)
        x.erase(x.find(c), 1);
      cout << y.size() << " " << u.size() << " " << z.size() << " " << b.h
           << " " << (x.empty() ? "-" : x) << " " << (u.empty() ? "-" : u)
           << " " << (z.empty() ? "-" : z) << " " << (y.empty() ? "-" : y)
           << " " << v << "\n";
    }
    if (sum != b.num) {
      bad++;
      if (bad < 12)
        cerr << "unequal " << b.r << " " << b.x << " " << b.y << " " << b.num
             << " " << sum << endl;
    }
  }
  cerr << "bad " << bad << " negative " << neg << endl;
  assert(!bad && !neg);
}

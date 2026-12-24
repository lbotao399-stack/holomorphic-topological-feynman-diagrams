#include "pair.hpp"
struct Op {
  int i, j, k, c;
};
struct Item {
  int channel;
  vector<Op> op;
};
using Orders = map<V, map<V, vector<Item>>>;
Orders readops(int h) {
  ifstream f("o" + to_string(h));
  V w, v;
  int n, m;
  Orders o;
  while (f >> w[0] >> w[1] >> w[2] >> w[3] >> w[4] >> n) {
    auto &l = o[w];
    for (int r = 0; r < n; r++) {
      Item t;
      f >> v[0] >> v[1] >> v[2] >> v[3] >> v[4] >> t.channel >> m;
      for (int j = 0; j < m; j++) {
        Op a;
        f >> a.i >> a.j >> a.k >> a.c;
        t.op.push_back(a);
      }
      l[v].push_back(t);
    }
  }
  assert(f.eof());
  return o;
}
void action(const Terms &z, const Item &h, const Lookup &D, int m,
            ostream &out) {
  vector<uint64_t> y(m);
  for (const auto &[i, j, k, c] : h.op)
    for (const auto &[x, b] : z) {
      int scale = b * c % P;
      for (int a = 0; a < 3; a++) {
        int r = alpha(x, a) - 1;
        int e = expv(x, a, j), f = expv(x, a, k);
        if (e && (j != k ? f : e > 1)) {
          int coef = j == k ? (e * (e - 1)) / 2 : e * f;
          Key t = x - symbol(a, j) - symbol(a, k) + symbol(a, i);
          D.acc(key(t), coef * scale, y.data());
        }
        if (r == k && e) {
          Key t = x - symbol(a, j) - symbol(a + 4, r) + symbol(a + 4, i);
          D.acc(key(t), e * scale, y.data());
        } else if (r == j && f) {
          Key t = x - symbol(a, k) - symbol(a + 4, r) + symbol(a + 4, i);
          D.acc(key(t), f * scale, y.data());
        }
      }
    }
  for (auto t : y)
    out << " " << t % P;
  out << "\n";
}
uint32_t seed(const V &w, bool dual) {
  uint32_t u = dual ? 37855 : 1060349;
  for (int x : w)
    u = 17 * u + x;
  return u;
}
string file(const V &w) {
  string f = "raw/";
  for (int x : w)
    f += to_string(x) + "-";
  return f + "p";
}
void save(const Shape &s, const Mat &G) {
  ofstream f(file(s.w), ios::binary);
  for (auto &g : G) {
    auto z = rawpoly(g);
    int n = z.size();
    assert(n > 0);
    f.write((char *)&n, sizeof(n));
    for (auto [k, c] : z) {
      f.write((char *)&k, sizeof(k));
      uint16_t a = c;
      f.write((char *)&a, sizeof(a));
    }
  }
  assert(f.good());
}
vector<Terms> load(V w, int m) {
  ifstream f(file(w), ios::binary);
  assert(f.good());
  vector<Terms> d;
  for (int j = 0; j < m; j++) {
    int n = 0;
    f.read((char *)&n, sizeof(n));
    assert(0 < n && n < 10000000);
    d.emplace_back(n);
    for (auto &[k, c] : d.back()) {
      f.read((char *)&k, sizeof(k));
      uint16_t a;
      f.read((char *)&a, sizeof(a));
      c = a;
    }
  }
  assert(f.good());
  return d;
}
int main(int argc, char **argv) {
  setup();
  int h = atoi(argv[1]);
  auto o = readops(h);
  map<V, int> dim;
  for (int degree = max(3, h - 1); degree <= h; degree++) {
    for (auto s : read(degree)) {
      dim[s.w] = s.m;
      if (argc > 2 && string(argv[2]) == "prepare" && degree == h) {
        rng.seed(seed(s.w, false));
        auto G = s.choose();
        assert(int(G.size()) == s.m);
        save(s, G);
        cerr << "raw " << s.w << s.m << " " << timing() << endl;
      }
    }
  }
  if (argc > 2 && string(argv[2]) == "prepare")
    return 0;
  for (auto s : read(h)) {
    auto w = s.w;
    rng.seed(seed(w, true));
    Dual dual(s, load(w, s.m));
    cout << "W " << w << s.m << '\n';
    for (auto &row : dual.Gram) {
      for (int t : row)
        cout << " " << t;
      cout << "\n";
    }
    Lookup D(dual.data, false);
    dual.data.clear();
    for (auto &[v, ls] : o[w]) {
      auto raw = load(v, dim.at(v));
      for (auto &op : ls) {
        cout << "X " << v << op.channel << " " << raw.size() << '\n';
        for (auto &z : raw)
          action(z, op, D, s.m, cout);
      }
    }
    cout << flush;
    cerr << "done " << w << timing() << endl;
  }
}

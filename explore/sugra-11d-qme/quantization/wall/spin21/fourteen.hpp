#include <fstream>
#include <map>
#include <sstream>
using Triple = array<int, 3>;
using Factors = map<Triple, int>;
map<Triple, Factors> formulas;
void load14(const string &name) {
  ifstream in(name);
  string line;
  int fac[15] = {1};
  for (int i = 1; i <= 14; i++)
    fac[i] = mod(i * fac[i - 1]);
  while (getline(in, line))
    if (line.size()) {
      istringstream f(line);
      string c, s;
      f >> c >> s;
      int n = s.size();
      vector<int> r, y;
      int m = 1;
      for (int i = 0; i < n; i++) {
        string h;
        f >> h;
        int a = digit(s[i]), b = digit(h[1]);
        r.push_back(a);
        y.push_back(b);
        assert(digit(h[0]) + b == a && digit(h[2]) == 0);
        m = mod(1LL * m * fac[a - b] * fac[b]);
      }
      int v;
      f >> v;
      m = mod(m * v);
      vector<int> t(n);
      iota(t.begin(), t.end(), 0);
      do {
        Triple a{}, b{};
        for (int i = 0; i < n; i++) {
          a[i] = r[t[i]];
          b[i] = y[t[i]];
        }
        int &z = formulas[a][b];
        z = mod(z + m);
      } while (next_permutation(t.begin(), t.end()));
    }
  assert(!formulas.empty());
}
struct Sup {
  int f, u, v, t, h;
  vector<int> perm;
  template <typename T>
  bool apply(Shape &sh, T &spin, Rank &rank, int index) const {
    int single[7][3] = {{14},   {10, 4},   {4, 10},  {8, 6},
                        {6, 8}, {6, 4, 4}, {4, 6, 4}};
    int pair[7][3] = {{10, 4},   {4, 10},   {8, 6},   {6, 8},
                      {6, 4, 4}, {4, 6, 4}, {4, 4, 6}};
    vector<int> pivot[6];
    assert(0 <= index && index < 7);
    for (int i = 0; i <= index; i++) {
      int *r = (v ? pair : single)[i];
      Triple spec{r[0], r[1], r[2]};
      Plan z;
      z.b.push_back({r[0], f, u});
      if (r[1])
        z.b.push_back({r[1], q - 14 - f, v});
      if (r[2])
        z.b.push_back({r[2], 0, 0});
      int idx = 0, p0 = 0, p1 = perm.size(), scale = 1;
      for (auto b : z.b) {
        int c = b.act() + (idx == 0 ? t : idx == 1 ? h : 0);
        assert(c <= b.len());
        for (int l = 0; l < c; l++)
          z.a.push_back(perm[p0++]);
        for (int l = c; l < b.len(); l++)
          z.a.push_back(p1++);
        if (!b.d)
          scale *= 2 * b.r;
        idx++;
      }
      assert(p0 == perm.size() && p1 == q);
      vector<int> x(nspin + 6);
      auto &tab = formulas.at(spec);
      x[nspin] = mod(scale * tab[{}]);
      for (int j = 0; j <= 4; j++)
        if (j <= u + t && 4 - j <= v + h)
          x[nspin + 1 + j] = mod(scale * tab[{j, 4 - j, 0}]);
      spin.column(sh.eval(z), x);
      bool skip = false;
      for (int b = 0; b < 6; b++)
        if (x[nspin + b]) {
          if (pivot[b].empty()) {
            int g = inv(x[nspin + b]);
            for (auto &w : x)
              w = mod(g * w);
            pivot[b] = x;
            skip = true;
            break;
          }
          int g = x[nspin + b];
          for (int l = 0; l < x.size(); l++)
            x[l] = mod(x[l] - g * pivot[b][l]);
        }
      if (skip)
        continue;
      x.resize(nspin);
      if (i == index)
        return rank.push(x);
    }
    return false;
  }
};

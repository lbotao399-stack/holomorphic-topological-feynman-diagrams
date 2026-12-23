#include "stage.hpp"
int digit(char c) { return c < 'A' ? c - '0' : 10 + c - 'A'; }
struct Input {
  int r, s, m = 0, w;
  string name;
  Dims d;
  int n[10]{};
  Input(int code, string part) : r(code / 10), s(code % 10), name(part) {
    assert(r + s >= 2 && r <= 2 && s <= 2);
    ifstream f("shapes");
    int a, b, h, c, t;
    string x, p;
    while (f >> a >> b >> h >> x >> p >> c >> t) {
      if (a != r || b != s || p != part)
        continue;
      if (m)
        assert(m == c);
      m = c;
      n[h] += t;
      if (h < 8)
        continue;
      Shape g{4, {}, s, 4, r};
      for (char z : x)
        g.x.push_back(digit(z));
      for (char z : p)
        g.x.push_back(digit(z) - 1);
      while (g.h() < h)
        g.x.push_back(-1);
      assert(g.h() == h && g.l() == int(x.size()));
      assert(accumulate(g.x.begin(), g.x.end(), 0) == 14);
      assert(is_sorted(g.x.begin(), g.x.begin() + g.l()));
      assert(is_sorted(g.x.begin() + g.l(), g.x.end(), greater<int>()));
      assert(d.emplace(g, t).second);
    }
    assert(f.eof() && m > 0 && n[8]);
    w = 0;
    for (char c : part)
      w += digit(c);
    w -= r + s;
  }
  int budget() const { return n[8] - n[7] + n[6] - n[5] + n[4]; }
  bool staged() const { return n[8] > 11200; }
  void report(int fresh, int probes, int rank) const {
    cout << r << " " << s << " " << w << " " << name << " " << m << " " << fresh
         << " " << probes << " " << rank << endl;
  }
};

#include "exchange.h"
#include "pair.h"
#include "traces.h"
// Check the bracket and invariant form over the integers after multiplying the
// structure constants by three. The central scalar in End(9) acts trivially.
void check_lie() {
  using namespace exchange;
  Lie a;
  using LieRow = vector<pair<int, int>>;
  vector<vector<LieRow>> bracket(249, vector<LieRow>(249));
  int start[3] = {0, 81, 165};
  for (int i = 0; i < 249; i++)
    for (int s = 0; s < 3; s++)
      for (auto [k, j, z] : a.rep[i][s]) {
        int v = mod(3 * z);
        if (v > prime / 2)
          v -= prime;
        assert(abs(v) <= 3);
        bracket[i][j + start[s]].emplace_back(
            k + start[(s + Lie::degree(i)) % 3], v);
      }
  auto coeff = [&](int i, int j, int k) {
    int c = 0;
    for (auto [l, z] : bracket[i][j])
      if (l == k)
        c += z;
    return c;
  };
  for (int i = 0; i < 249; i++)
    for (int j = 0; j < 249; j++)
      for (auto [k, z] : bracket[i][j]) {
        assert(z == coeff(i, j, k));
        assert(-z == coeff(j, i, k));
        assert(z == coeff(j, Lie::dual(k), Lie::dual(i)));
      }
  array<int, 249> sums{};
  for (int i = 0; i < 249; i++)
    for (int j = i + 1; j < 249; j++)
      for (int k = j + 1; k < 249; k++) {
        auto term = [&](int i, int j, int k) {
          for (auto [b, x] : bracket[j][k])
            for (auto [t, y] : bracket[i][b])
              sums[t] += x * y;
        };
        term(i, j, k);
        term(j, k, i);
        term(k, i, j);
        for (auto v : sums)
          assert(v == 0);
      }
  cout << "three times the bracket on 249 basis elements: skew, invariant "
          "form, Jacobi"
       << endl;
}
int main() {
  check_lie();
  exchange::Exchange ex;
  ex.check();
  string name;
  int raw, marked, joined, ranked = 0;
  while (cin >> name >> raw >> marked >> joined) {
    Shape sh(name);
    EvalPlan ep;
    vector<Col> cols(raw + marked);
    for (int i = 0; i < cols.size(); i++) {
      string rec;
      assert(cin >> rec);
      cols[i].marked = i >= raw;
      sh.column(cols[i], rec, ep);
    }
    ep.prepare();
    exchange::Trie trie;
    vector<pair<exchange::Chan, bool>> channels;
    for (int i = 0; i < joined; i++) {
      assert(name == "a9" || name == "b8" || name == "c7" || name == "d6");
      string rec;
      assert(cin >> rec);
      bool metric = rec.size() == 14;
      int cut = metric ? 2 : 1;
      assert(rec.size() == cut + 12 && rec[cut] == '/' &&
             (!metric || rec[0] == '0'));
      channels.emplace_back(exchange::candidate(dig(name[1]), dig(rec[cut - 1]),
                                                rec.substr(cut + 1), trie,
                                                metric),
                            metric);
    }
    bool plus =
        name == "f3" || name == "g21" || name == "f31" || name == "f211";
    pair153::Sym m;
    pair153::Gcol highest;
    if (plus)
      highest = pair153::create(sh, m);
    int target = cols.size() + channels.size() + plus;
    Rank r(target);
    for (int row = 0; row < target + 8 && r.n < target; row++) {
      vector<Grad> g;
      auto words = ep.get(row, g);
      vector<int> values;
      for (auto &col : cols)
        values.push_back(evalcol(col, words, g));
      if (plus)
        values.push_back(pair153::eval153(highest, m.run(row)));
      if (joined) {
        vector<exchange::Vec> p(7, exchange::Vec(exchange::total));
        exchange::left<81>(row, p);
        exchange::left<84>(row, p);
        if (!row)
          exchange::polynomial(p, ex);
        for (int j = 0; j <= 6; j++)
          p[j] = ex.phi(p[j]);
        exchange::Vec v(trie.idx.size());
        trie.run<81>(row, v, p);
        trie.run<84>(row, v, p);
        int xx = 0;
        auto X = element(row, 1);
        for (int i = 0; i < 9; i++)
          xx = mod(xx + X[i][i] * X[i][i]);
        for (auto &[c, metric] : channels)
          values.push_back(mod((metric ? xx : 1) * c.eval(v)));
      }
      assert(values.size() == target);
      r.add(std::move(values));
    }
    cout << sh.q << " " << name << " ordinary " << raw << " marked " << marked
         << " new " << plus << " exchange " << joined << " rank " << r.n << "/"
         << target << endl;
    assert(r.n == target);
    ranked += r.n;
  }
  assert(cin.eof());
  cout << "rank sum " << ranked << endl;
}

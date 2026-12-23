// Recover a rational weight-22 area representative modulo 251.
#define main rank_main
#include "../../../further-twist/coherence/translations/ranks.cpp"
#undef main
#include <fstream>
using Row = vector<uint32_t>;
struct Slot {
  Profile p;
  Word w;
};
using Spots = map<Profile, vector<pair<Word, int>>>;
struct Differential {
  Chains source, target;
  vector<Slot> cols;
  Differential(int wt, int len) : source(wt, len), target(wt, len - 1) {
    for (auto *b : source.ordered(false)) {
      Evaluation ev(b->sh);
      for (auto &w : ev.basis()) {
        target.hit(int(cols.size()), b->sh.degrees, w);
        cols.push_back({b->sh.degrees, w});
      }
    }
    assert(int(cols.size()) == source.dimension);
  }
  vector<Row> rows(Block &block) {
    Evaluation ev(block.sh);
    vector<Row> v(block.sh.dim, Row(source.dimension));
    for (auto &t : block.entries) {
      auto a = ev(t.word);
      for (int i = 0; i < block.sh.dim; i++)
        v[i][t.source] += red(t.coeff) * a[i];
    }
    for (auto &u : v)
      for (auto &x : u)
        x %= prime;
    return v;
  }
};
Spots cycle() {
  translations = 2;
  Differential c(22, 9);
  int n = c.source.dimension;
  Rank r(n);
  for (auto *b : c.target.ordered(true))
    for (auto &row : c.rows(*b))
      r.add(row);
  assert(r.total == 5249 && n == 9019);
  mt19937 rng(87576);
  vector<int> z(n);
  Spots spots;
  for (int i = n - 1; i >= 0; i--) {
    auto &a = r.basis[i];
    if (a.empty())
      z[i] = rng() % prime;
    else {
      int sum = 0;
      for (int j = i + 1; j < n; j++)
        sum += a[j - i] * z[j];
      z[i] = red(-sum);
    }
    auto &b = c.cols[i];
    if (b.p[0] == 1 && b.p[1] == 1) {
      assert(!b.w[0] && b.w[1] == 1);
      Word w{};
      copy_n(b.w.begin() + 2, 7, w.begin());
      spots[b.p.substr(2)].push_back({w, z[i]});
    }
  }
  // Check that the test is a full relative cycle before dropping translations.
  for (auto *b : c.target.ordered(false))
    for (const auto &row : c.rows(*b))
      assert(red(inner_product(z.begin(), z.end(), row.begin(), int64_t(0))) ==
             0);
  return spots;
}
int main(int argc, char **argv) {
  assert(argc == 2);
  tables();
  Spots spots = cycle();
  translations = 0;
  Differential f(24, 8);
  int n = f.source.dimension, m = f.target.dimension;
  assert(n == 3534 && m == 4281);
  // Attach the cycle value and an identity block to the positive boundary.
  Rank tests(n + 1 + m);
  vector<pair<Shape *, int>> labels;
  auto b = f.target.ordered(true);
  sort(b.begin(), b.end(), [](auto u, auto v) {
    if (u->sh.zero != v->sh.zero)
      return u->sh.zero < v->sh.zero;
    return u->sh.degrees < v->sh.degrees;
  });
  int nn = 0;
  for (auto *t : b) {
    auto &sh = t->sh;
    Evaluation eval(sh);
    auto a = f.rows(*t);
    vector<int> pairings(sh.dim);
    for (auto &[w, c] : spots.at(sh.degrees)) {
      auto z = eval(w);
      for (int i = 0; i < sh.dim; i++)
        pairings[i] = red(pairings[i] + c * z[i]);
    }
    for (int i = 0; i < sh.dim; i++) {
      auto &r = a[i];
      r.resize(n + m + 1);
      r[n] = pairings[i];
      r[n + 1 + nn++] = 1;
      labels.push_back({&sh, i});
      for (int j = 0; j <= n; j++) {
        int v = r[j] % prime;
        if (!v)
          continue;
        auto &p = tests.basis[j];
        if (p.empty()) {
          p.resize(n + m + 1 - j);
          for (int k = j; k <= n + nn; k++)
            p[k - j] = red(int(r[k] % prime) * inverse[v]);
          tests.total++;

          break;
        }
        for (int k = j + 1; k <= n + nn; k++)
          r[k] += (prime - v) * p[k - j];
      }
    }
  }

  assert(nn == m && tests.total == 2267 && !tests.basis[n].empty());
  // Each stored row is scaled to have first nonzero entry 1.
  // The pivot at n reads (zero boundary, pairing 1, cochain coefficients).
  auto &sol = tests.basis[n];
  ofstream out(argv[1]);
  assert(out);
  int size = 0, terms = 0;
  Row check(n);
  int hit = 0;
  for (auto *t : b) {
    auto &sh = t->sh;
    Evaluation ev(sh);
    auto a = f.rows(*t);
    vector<int> c(sh.dim);
    for (int i = 0; i < m; i++)
      if (labels[i].first == &sh)
        c[labels[i].second] = sol[i + 1];
    if (*max_element(c.begin(), c.end()) == 0)
      continue;
    for (int j = 0; j < sh.dim; j++)
      for (int k = 0; k < n; k++)
        check[k] += c[j] * a[j][k];
    auto value = [&](Word w) {
      auto z = ev(w);
      return red(inner_product(c.begin(), c.end(), z, 0));
    };
    for (auto &[w, v] : spots.at(sh.degrees))
      hit = red(hit + v * value(w));
    int before = size;
    Word w{};
    vector<Word> all;
    ev.enumerate(0, 0, 0, w, all);
    for (auto &v : all) {
      int a = value(v);
      if (!a)
        continue;
      out << a << " 1 0 1 1";
      for (int j = 0; j < 7; j++)
        out << " " << int(sh.degrees[j]) << " " << int(v[j]);
      out << "\n";
      size++;
    }
    if (before < size)
      terms++;
  }
  for (int v : check)
    assert(red(v) == 0);
  out.close();
  assert(hit == 1 && out.good() && terms == 153 && size == 144299);
  cout << "weight 22 degree 9 over " << prime << ", full boundary " << 5249
       << ", positive boundary " << tests.total - 1 << "\n";
  cout << "profiles " << terms << " terms " << size << " pairing " << hit
       << "\n";
}

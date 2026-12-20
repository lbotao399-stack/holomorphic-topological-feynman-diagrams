// Invariant tests on the relative chains of Hamiltonian fields in the plane.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <map>
#include <numeric>
#include <random>
#include <string>
#include <utility>
#include <vector>
#ifdef NDEBUG
#error "Keep assertions enabled"
#endif
using namespace std;
using Byte = uint8_t;
using Word = array<Byte, 20>;
using Profile = string;
int prime = 251;
int translations = 2;
int inverse[256], binom[80][80], falling[80][80];
uint64_t choose[40][20];
int red(int64_t a) {
  int k = int(a % prime);
  return k < 0 ? k + prime : k;
}
void tables() {
  assert(prime == 251 || prime == 239);
  for (int i = 1; i < prime; i++) {
    for (int j = 1; j < prime; j++)
      if (i * j % prime == 1)
        inverse[i] = j;
    assert(inverse[i]);
  }
  for (int i = 0; i < 80; i++) {
    binom[i][0] = falling[i][0] = 1;
    for (int j = 1; j <= i; j++) {
      binom[i][j] = red(binom[i - 1][j] + binom[i - 1][j - 1]);
      falling[i][j] = red(falling[i][j - 1] * (i + 1 - j));
    }
  }
  // Combinadic offsets for the occupied slots in a single exterior power.
  for (int i = 0; i < 40; i++) {
    choose[i][0] = 1;
    for (int j = 1; j <= min(i, 19); j++)
      choose[i][j] = choose[i - 1][j] + choose[i - 1][j - 1];
  }
}
struct Rank {
  int n, total = 0;
  vector<vector<Byte>> basis;
  explicit Rank(int w) : n(w), basis(w) {
    assert(0 <= n && n < 65000);
    assert(uint64_t(n) * (prime - 1) * (prime - 1) + prime < 1ull << 32);
  }
  bool add(vector<uint32_t> &x) {
    assert(int(x.size()) == n);
    for (int i = 0; i < n; i++) {
      uint32_t v = x[i] % prime;
      if (!v)
        continue;
      auto &b = basis[i];
      if (b.empty()) {
        b.resize(n - i);
        for (int j = i; j < n; j++)
          b[j - i] = red(int(x[j] % prime) * inverse[v]);
        assert(b.front() == 1);
        total++;
        return true;
      }
      uint32_t mult = prime - v;
      const auto *row = b.data();
      for (int j = i + 1; j < n; ++j)
        x[j] += mult * row[j - i];
    }
    return false;
  }
};
int offset(const Byte *w, int m) {
  int z = 0;
  for (int i = 0; i < m; i++) {
    assert(w[i] < 40 && i + 1 < 20);
    assert(choose[w[i]][i + 1] < 1024);
    z += choose[w[i]][i + 1];
  }
  return z;
}

// A copy of Sym^h in an exterior power of Sym^d is tested by a highest
// component annihilating F from weight h+2. Its other components follow by E.
struct Subset {
  Word cols{};
  int weight = 0;
  vector<Byte> values;
};
struct Fibre {
  int d, m, top;
  vector<Subset> sub;
  vector<int> heads;
  void fill(int left, int first, int sum, Word &w) {
    if (!left) {
      auto &z = sub.at(offset(w.data(), m));
      z.cols = w;
      z.weight = 2 * sum - d * m;
      return;
    }
    for (int i = first; i <= d + 1 - left; i++) {
      w[m - left] = i;
      fill(left - 1, i + 1, sum + i, w);
    }
  }
  template <class F> void action(int index, int dir, F record) const {
    Word w = sub[index].cols;
    for (int a = 0; a < m; a++) {
      int u = w[a] + dir;
      if (u < 0 || u > d || (0 <= a + dir && a + dir < m && w[a + dir] == u))
        continue;
      int coeff = dir == 1 ? d - w[a] : w[a];
      w[a] = u;
      int id = offset(w.data(), m);
      assert(sub[id].weight == sub[index].weight + 2 * dir);
      record(id, coeff);
      w[a] -= dir;
    }
  }
  Fibre(int degree, int number) : d(degree), m(number), top(m * (d + 1 - m)) {
    assert(d >= 1 && d <= 36 && m && m <= d + 1 && m < 20 && top < 80);
    assert(choose[d + 1][m] < 1024);
    int n = choose[d + 1][m];
    assert(n > 0 && n < 1024);
    sub.resize(n);
    Word w{};
    fill(m, 0, 0, w);
    map<int, vector<int>> rows;
    vector<int> within(n);
    for (int i = 0; i < n; i++) {
      auto &v = rows[sub[i].weight];
      within[i] = v.size();
      v.push_back(i);
    }
    int size = 0;
    for (int h = top; h >= 0; h -= 2) {
      const auto &W = rows[h];
      int z = W.size();
      Rank F(z);
      for (int i : rows[h + 2]) {
        vector<uint32_t> col(z);
        action(i, -1, [&](int j, int c) { col[within[j]] = c; });
        bool ok = F.add(col);
        assert(ok);
      }
      for (int k = 0; k < z; k++)
        if (F.basis[k].empty()) {
          vector<int> values(n);
          values[W[k]] = 1;
          for (int j = z - 1; j >= 0; j--) {
            const auto &row = F.basis[j];
            if (row.empty())
              continue;
            int dot = 0;
            for (int u = j + 1; u < z; u++)
              dot += row[u - j] * values[W[u]];
            values[W[j]] = red(-dot);
          }
          for (int step = 1; step <= h; step++)
            for (int i : rows[h - 2 * step]) {
              int sum = 0;
              action(i, 1, [&](int j, int c) { sum += c * values[j]; });
              values[i] = red(sum * inverse[step]);
            }
          // Check both Lie algebra actions on every monomial.
          for (int i = 0; i < n; i++) {
            int a = (h + sub[i].weight) / 2;
            for (int dir : {-1, 1}) {
              int sum = 0;
              action(i, dir, [&](int j, int c) { sum += c * values[j]; });
              assert(red(sum - (dir == 1 ? h - a : a) * values[i]) == 0);
            }
            sub[i].values.push_back(values[i]);
          }
          heads.push_back(h);
          size += h + 1;
        }
    }
    assert(size == n);
  }
};
map<pair<int, int>, Fibre> fibres;
const Fibre *get_fibre(int d, int m) {
  return &fibres.try_emplace(make_pair(d, m), d, m).first->second;
}

// T_s on monomials of degrees a,b with p exponents i,j.
int transvectant(int a, int b, int s, int i, int j) {
  int64_t z = 0;
  for (int t = 0; t <= s; t++) {
    int64_t u = int64_t(binom[s][t]) * falling[i][s - t] * falling[a - i][t] *
                falling[j][t] * falling[b - j][s - t];
    z += (t % 2 ? -u : u);
  }
  return red(z);
}
struct Coupling {
  int a, b, s;
  vector<Byte> table;
  Coupling(int aa, int bb, int ss) : a(aa), b(bb), s(ss) {
    assert(a < 80 && b < 80 && s <= min(a, b));
    for (int i = 0; i <= a; i++)
      for (int j = 0; j <= b; j++)
        table.push_back(transvectant(a, b, s, i, j));
  }
};
map<array<int, 3>, Coupling> couplings;
struct Step {
  int left, right;
  const Coupling *pairing;
};
struct Shape {
  Profile degrees;
  vector<const Fibre *> pieces;
  vector<int> capacity;
  int dim, zero;
  explicit Shape(const Profile &d) : degrees(d) {
    assert(is_sorted(d.begin(), d.end()) && d.size() <= 20);
    assert(count(d.begin(), d.end(), char(1)) <= translations);
    for (int j = 0; j < int(d.size());) {
      int k = j + 1;
      while (k < int(d.size()) && d[j] == d[k])
        k++;
      pieces.push_back(get_fibre(d[j], k - j));
      j = k;
    }
    int n = pieces.size();
    capacity.resize(n + 1);
    for (int i = n - 1; i >= 0; i--)
      capacity[i] = capacity[i + 1] + pieces[i]->top;
    assert(capacity[0] < 80);
    array<int64_t, 161> c{}, d2{};
    c[80] = 1;
    for (const auto *p : pieces) {
      d2.fill(0);
      for (int j = 1; j < 160; j++)
        if (c[j])
          for (const auto &u : p->sub) {
            assert(0 < j + u.weight && j + u.weight < 160);
            assert(d2[j + u.weight] < (1LL << 60) && c[j] < (1LL << 60));
            d2[j + u.weight] += c[j];
          }
      c = d2;
    }
    assert(0 <= c[82] && c[82] <= c[80] && c[80] < 1000000);
    zero = c[80];
    dim = zero - int(c[82]);
  }
};
struct Evaluation {
  const Shape &sh;
  vector<vector<Step>> layers;
  vector<Byte> last, now;
  int width = 1;
  explicit Evaluation(const Shape &s) : sh(s) {
    vector<int> heads = {0};
    for (int i = 0; i < int(sh.pieces.size()); i++) {
      const auto &h = sh.pieces[i]->heads;
      int cap = sh.capacity[i + 1];
      auto &layer = layers.emplace_back();
      vector<int> next;
      for (int j = 0; j < int(heads.size()); j++)
        for (int k = 0; k < int(h.size()); k++) {
          int a = heads[j], b = h[k];
          for (int t = 0; t <= min(a, b); t++) {
            int c = a + b - 2 * t;
            if (c > cap)
              continue;
            auto &pairing =
                couplings.try_emplace(array<int, 3>{a, b, t}, a, b, t)
                    .first->second;
            layer.push_back({j, k, &pairing});
            next.push_back(c);
          }
        }
      heads.swap(next);
      width = max(width, int(heads.size()));
    }
    assert(int(heads.size()) == sh.dim);
    last.resize(width);
    now.resize(width);
  }
  const Byte *operator()(const Word &w) {
    int pos = 0, weight = 0;
    last[0] = 1;
    for (int l = 0; l < int(layers.size()); l++) {
      const Fibre &f = *sh.pieces[l];
      const Subset &u = f.sub.at(offset(w.data() + pos, f.m));
      assert(equal(w.begin() + pos, w.begin() + pos + f.m, u.cols.begin()));
      pos += f.m;
      int ii = 0;
      for (const auto &step : layers[l]) {
        int v = last[step.left] * u.values[step.right];
        if (v) {
          const Coupling &a = *step.pairing;
          int i = (a.a + weight) / 2, j = (a.b + u.weight) / 2;
          assert(i >= 0 && i <= a.a && j >= 0 && j <= a.b);
          v = (v * a.table[i * (a.b + 1) + j]) % prime;
        }
        now[ii++] = v;
      }
      weight += u.weight;
      last.swap(now);
    }
    assert(!weight && pos == int(sh.degrees.size()));
    return last.data();
  }
  void enumerate(int k, int pos, int weight, Word &w, vector<Word> &out) const {
    if (abs(weight) > sh.capacity[k])
      return;
    if (k == int(sh.pieces.size())) {
      out.push_back(w);
      return;
    }
    auto &f = *sh.pieces[k];
    for (auto &s : f.sub) {
      copy_n(s.cols.begin(), f.m, w.begin() + pos);
      enumerate(k + 1, pos + f.m, weight + s.weight, w, out);
    }
  }
  vector<Word> basis() {
    vector<Word> all, selected;
    if (!sh.dim)
      return selected;
    Word w{};
    enumerate(0, 0, 0, w, all);
    assert(int(all.size()) == sh.zero);
    // Deterministic Fisher-Yates. This only orders candidate source columns.
    mt19937 rng(7);
    for (int i = int(all.size()); i > 1; i--)
      swap(all[i - 1], all[rng() % i]);
    Rank rank(sh.dim);
    for (const Word &x : all) {
      auto z = (*this)(x);
      vector<uint32_t> col(z, z + sh.dim);
      if (rank.add(col))
        selected.push_back(x);
      if (rank.total == sh.dim)
        break;
    }
    assert(rank.total == sh.dim);
    return selected;
  }
};

struct Entry {
  Word word;
  int source, coeff;
};
struct Block {
  Shape sh;
  vector<Entry> entries;
  explicit Block(const Profile &p) : sh(p) {}
};
struct Chains {
  int r, n, dimension = 0;
  map<Profile, Block> blocks;
  Chains(int r, int n) : r(r), n(n) {
    Profile s;
    generate(1, n, r, s);
  }
  void generate(int deg, int left, int rem, Profile &p) {
    if (!left) {
      if (!rem) {
        auto [it, ok] = blocks.try_emplace(p, p);
        assert(ok);
        dimension += it->second.sh.dim;
      }
      return;
    }
    for (int i = deg; i <= rem / left + 2; i++) {
      if (i == 2)
        continue;
      int cap = min(left, i == 1 ? translations : i + 1);
      int total = rem;
      for (int j = 1; j <= cap; j++) {
        p += char(i);
        total -= i - 2;
        generate(max(3, i + 1), left - j, total, p);
      }
      p.resize(p.size() - cap);
    }
  }
  void hit(int col, const Profile &d, const Word &a) {
    const int len = n + 1;
    for (int j = 0; j < len; j++)
      for (int k = j + 1; k < len; k++) {
        int c = int(a[j]) * d[k] - int(a[k]) * d[j];
        if (!c)
          continue;
        int h = d[j] + d[k] - 2, v = a[j] + a[k] - 1;
        if (h == 0 || h == 2)
          continue;
        assert(0 <= v && v <= h);
        Word z{};
        Profile target(n, ' ');
        int pos = 0;
        for (int i = 0; i < len; i++)
          if (i != j && i != k) {
            target[pos] = d[i];
            z[pos] = a[i];
            pos++;
          }
        assert(pos + 1 == n);
        while (pos && (target[pos - 1] > h ||
                       (target[pos - 1] == h && z[pos - 1] > v))) {
          target[pos] = target[pos - 1];
          z[pos] = z[pos - 1];
          --pos;
        }
        if (pos && target[pos - 1] == h && z[pos - 1] == v)
          continue;
        target[pos] = h;
        z[pos] = v;
        auto &panel = blocks.at(target);
        if (panel.sh.dim)
          panel.entries.push_back({z, col, ((j + k + pos) & 1) ? -c : c});
      }
  }
  vector<Block *> ordered(bool byhits) {
    vector<Block *> ans;
    for (auto &[d, t] : blocks)
      if (t.sh.dim)
        ans.push_back(&t);
    sort(ans.begin(), ans.end(), [byhits](auto a, auto b) {
      if (byhits && a->entries.size() != b->entries.size())
        return a->entries.size() < b->entries.size();
      if (a->sh.dim != b->sh.dim)
        return a->sh.dim < b->sh.dim;
      return a->sh.degrees < b->sh.degrees;
    });
    return ans;
  }
};
static bool verbose = false;
void check_rank(int r, int n, int stop) {
  Chains source(r, n), target(r, n - 1);
  int width = source.dimension;
  if (stop < 0)
    stop = width;
  assert(stop <= width);
  if (verbose)
    cerr << "source " << width << " target " << target.dimension << " blocks "
         << source.blocks.size() << " " << target.blocks.size() << "\n";
  int col = 0;
  for (Block *block : source.ordered(false)) {
    auto &sh = block->sh;
    Evaluation eval(sh);
    for (auto &w : eval.basis())
      target.hit(col++, sh.degrees, w);
  }
  assert(col == width);
  if (verbose)
    cerr << "formed " << r << " " << n << " cols " << width << " \n";
  Rank rank(width);
  int processed = 0;
  int64_t emitted = 0;
  for (Block *panel : target.ordered(true)) {
    if (rank.total >= stop)
      break;
    if (panel->entries.empty())
      continue;
    int dim = panel->sh.dim;
    Evaluation eval(panel->sh);
    auto &e = panel->entries;
    sort(e.begin(), e.end(), [](auto &a, auto &b) { return a.word < b.word; });
    assert(uint64_t(dim) * width < 30000000);
    vector<vector<uint32_t>> rows(dim, vector<uint32_t>(width));
    Word last{};
    const Byte *values = nullptr;
    for (auto &t : e) {
      if (!values || last != t.word) {
        last = t.word;
        values = eval(last);
      }
      int c = red(t.coeff);
      for (int i = 0; i < dim; i++)
        if (values[i])
          rows[i][t.source] += c * values[i];
    }
    emitted += e.size();
    for (auto &row : rows) {
      for (auto &n0 : row)
        n0 %= prime;
      rank.add(row);
    }
    processed++;
    if (verbose && (processed % 100 == 0 || dim >= 150))
      cerr << "  " << processed << " blocks rank " << rank.total << " dim "
           << dim << " entries " << emitted << "\n";
    vector<Entry>().swap(e);
  }
  cout << "cap " << translations << " weight " << r << " degree " << n
       << " dimensions " << width << " " << target.dimension << " rank "
       << rank.total << " mod " << prime << " projected " << processed
       << " blocks " << emitted << " entries" << endl;
}
int main(int argc, char **argv) {
  assert(argc >= 3 && argc <= 7);
  int r = stoi(argv[1]), n = stoi(argv[2]);
  assert(2 <= r && r <= 32 && r % 2 == 0 && 2 <= n && n <= 18);
  if (argc >= 4)
    prime = stoi(argv[3]);
  if (argc >= 6)
    translations = stoi(argv[5]);
  assert(0 <= translations && translations <= 2);
  verbose = argc >= 7;
  tables();
  check_rank(r, n, argc >= 5 ? stoi(argv[4]) : -1);
  return 0;
}

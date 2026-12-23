// Two consecutive Laurent maps with B terms eliminated by triangular
// substitution. Arguments T, n-1, effective h, lower and upper signed degrees,
// highest pole, and number of counted b_{0,r}. Without further arguments emit
// generator requests. With a batch width and projection count read the
// coefficients and bound both ranks. Optional last argument +1 or -1 selects
// only one side for the additional ranks. Prefix --from-pole p with p>1
// in the one-exterior Laurent test to use mixed-closed.py and omit lower poles.
// Prefix --leading-pole p or --linear-pole p to keep just the
// indicated pole in the exterior test. The latter also fixes length.
// In these modes set the last filtration argument to 2 for the ordering
// of mixed-tail.md and 3 for mixed-zero.md. Keep the pole argument equal to p.
#ifdef MIXED_PANEL
#include "mixed-panel.hpp"
#endif
#include <algorithm>
#include <array>
#include <cstdint>
#include <ctime>
#include <functional>
#include <iostream>
#include <map>
#include <numeric>
#include <stdexcept>
#include <string>
#include <sys/resource.h>
#include <tuple>
#include <unordered_map>
#include <utility>
#include <vector>
using namespace std;

constexpr int prime = 1009;
long peak() {
  struct rusage t;
  getrusage(RUSAGE_SELF, &t);
#ifdef __APPLE__
  return t.ru_maxrss / (1 << 20);
#else
  return t.ru_maxrss / (1 << 10);
#endif
}
double elapsed() { return double(clock()) / CLOCKS_PER_SEC; }
int cut = 1;
bool leading = false, linear = false;
int tile_size = 256;
int projection = 4;

int mod(int64_t x) {
  int v = x % prime;
  return v < 0 ? v + prime : v;
}
void require(bool b) {
  if (!b)
    throw runtime_error("rank check failed");
}
int inverse(int x) {
  require(x != 0);
  int y = 1;
  for (int e = prime - 2; e; e >>= 1) {
    if (e & 1)
      y = mod(y * x);
    x = mod(x * x);
  }
  return y;
}
int getint() {
  array<unsigned char, 4> raw{};
  cin.read(reinterpret_cast<char *>(raw.data()), 4);
  require(bool(cin));
  return raw[0] + (raw[1] << 8) + (raw[2] << 16) + (raw[3] << 24);
}
using VI = vector<int>;
struct Entry {
  unsigned row : 22;
  unsigned coeff : 10;
  Entry(int i, int v) : row(i), coeff(v) {
    require(int(row) == i && int(coeff) == v && i >= 0 && v > 0 && v < prime);
  }
};
static_assert(sizeof(Entry) == 4);
using Col = vector<Entry>;
using Mat = vector<Col>;

using Byte = unsigned char;
// A word consists of the pole followed by q exterior indices and the commuting
// indices. Both parts are sorted in the local order specified by Table.
using W = basic_string<Byte>;
struct Hash {
  size_t operator()(W const &w) const {
    return hash<string_view>{}(string_view((char const *)w.data(), w.size()));
  }
};
struct Letter {
  int e, s, j, r, id;
};
struct Term {
  W ex, mon;
  int a, coeff;
};
using Degree = array<int, 2>;
// Lower bound on total excess for k distinct exterior letters other
// than x. Additional letters beyond the first six all cost at least 5.
int least(int k) {
  constexpr int bounds[] = {0, -1, 0, 1, 4, 7, 12};
  require(k >= 0);
  return bounds[min(k, 6)];
}
struct Table {
  vector<Letter> letters[2];
  vector<Degree> cap[4];
  vector<vector<Term>> terms[4];
  int T, n, h, lo, hi, P, e, method;
  int idB = -1, idC = -1;
  Table(int T, int n, int h, int lo, int hi, int P, int method)
      : T(T), n(n), h(h), lo(lo), hi(hi), P(P), e(4 * T + h), method(method) {
    // The one-exterior Laurent test has no incoming map. Its signed
    // upper bound gives a bound on the sum of all commuting j indices.
    // In a leading-pole test a word contains at least n-2 odd letters.
    // After omitting any one there remain at least n-3.
    int margin = leading ? least(n - 3) : -1;
    int whole = leading ? least(n - 2) : -1;
    int scaling = 5 * T + 3 + 2 * cut;
    int index_limit = n == 1 ? (T + 3 * h / 2 - 3) / 2 + hi : e + 2;
    for (int j = 0; 4 * j <= e + 2 && j <= index_limit; j++)
      for (int r = 2; 4 * j + 2 * r - 4 <= e + 1 - whole; r++)
        if (j || r > 2)
          letters[0].push_back({4 * j + 2 * r - 4, 4 * j + 3 * r - 4, j, r, 0});
    for (int p = 2; 2 * p - 7 <= e + 2; p++)
      for (int s = 0; 2 * p + 4 * s - 7 <= e + 1 - margin; s++)
        if ((p > 2 || s) && (n != 1 || p + s <= index_limit + 2) &&
            (!leading || 3 * (2 * p + 4 * s - 7) + 2 * p <=
                             5 * (e + 1) - 3 * margin - 2 * scaling + 4))
          letters[1].push_back({2 * p + 4 * s - 7, p + 4 * s - 5, p, s, 0});
    for (int odd = 0; odd < 2; odd++) {
      auto &ls = letters[odd];
      require(ls.size() <= 256);
      sort(ls.begin(), ls.end(), [](auto const &a, auto const &b) {
        return tie(a.e, a.s, a.j, a.r) < tie(b.e, b.s, b.j, b.r);
      });
      for (int i = 0; i < int(ls.size()); ++i) {
        auto &g = ls[i];
        g.id = i;
        if (!odd && g.j == 0 && g.r == 3)
          idB = i;
        if (odd && g.j == 3 && g.r == 0)
          idC = i;
      }
    }
    require(idB == 0 && idC == 0);
    for (int t = 0; t < 4; t++) {
      cap[t].assign(letters[t % 2].size(), {-1, -1});
      terms[t].resize(letters[t % 2].size());
    }
  }
  void ask(int t, int id, int step, int maxa) {
    auto &r = cap[t][id];
    r[0] = max(r[0], step);
    r[1] = max(r[1], maxa);
  }
  void output() {
    cout << (cut > 1 && !leading ? 5 : 4) << '\n';
    for (int t = 0; t < 4; t++) {
      cout << t << " " << terms[t].size() << '\n';
      for (auto const &g : letters[t % 2]) {
        auto [s, a] = cap[t][g.id];
        cout << g.j << " " << g.r << " " << s << " " << a << '\n';
      }
    }
  }
  void read() {
    for (int t = 0; t < 4; t++)
      for (auto &v : terms[t]) {
        int count = getint();
        while (count--) {
          Term z;
          z.a = getint();
          z.coeff = getint();
          for (auto *p : {&z.ex, &z.mon}) {
            int n = getint();
            while (n--)
              p->push_back(getint());
          }
          v.push_back(std::move(z));
        }
        stable_sort(v.begin(), v.end(), [](auto const &a, auto const &b) {
          return a.a + a.mon.size() < b.a + b.mon.size();
        });
      }
    require(cin.peek() == EOF);
  }
};
struct Row {
  Table &t;
  int q, E;
  vector<W> words;
  int main = 0;
  VI degree;
  unordered_map<W, int, Hash> ids;
  int signed_degree(W const &w) const {
    return int(w.size()) - 1 - q - int(w[0]);
  }
  int grade(W const &w) const {
    int g = (signed_degree(w) - t.lo) * 32 + t.P - int(w[0]);
    if (leading) {
      if (t.method == 3) {
        // The length-preserving variation never increases this sum.
        // A term changing j=1 to j=0 stays on the diagonal.
        int sum = 0;
        for (size_t i = q + 1; i < w.size(); i++)
          sum += max(0, t.letters[0][w[i]].j - 1);
        require(sum < 32);
        return 256 * g + 32 - sum;
      }
      // At fixed length the b-variation strictly lowers the total j.
      // The odd variation preserves it and cannot remove c_{3,0}.
      int sum = 0;
      for (size_t i = q + 1; i < w.size(); i++)
        sum += t.letters[0][w[i]].j;
      require(sum < 32);
      return 256 * g + 4 * (32 - sum) + int(w[1] == t.idC);
    }
    for (int r = 3; r < 3 + t.method; r++) {
      int k = 0;
      for (size_t i = q + 1; i < w.size(); i++) {
        auto const &c = t.letters[0][w[i]];
        k += c.j == 0 && c.r == r;
      }
      require(k < 16);
      g = g * 16 + k;
    }
    return g;
  }
  Row(Table &table, int index)
      : t(table), q(t.n + index - 2), E(t.e + 1 - index) {
    if (q < 0)
      return;
    int maxs = 5 * t.T + 3 + 2 * t.P + 6;
    require(maxs < 256);
    vector<vector<W>> ev((E + 2) * 256);
    W curr;
    auto even = [&](auto &&self, int start, int e, int s) -> void {
      if (s > maxs || int(curr.size()) > t.hi + t.P)
        return;
      if (E - e >= -1)
        ev[e * 256 + s].push_back(curr);
      for (int i = start; i < int(t.letters[0].size()); i++) {
        auto &g = t.letters[0][i];
        if (e + g.e > E - (leading ? least(q) : -1))
          break;
        curr.push_back(i);
        self(self, i, e + g.e, s + g.s);
        curr.pop_back();
      }
    };
    even(even, int(leading && cut > 1), 0, 0);
    curr.push_back(0);
    vector<pair<int, W>> normal;
    vector<W> extra;
    auto exterior = [&](auto &&self, int start, int e, int s) -> void {
      if (int(curr.size()) == q + 1) {
        if (e > E || e < -1)
          return;
        for (int p = cut; p <= t.P; p++) {
          int want = 5 * t.T + 3 + 2 * p - s;
          if (want < 0 || want > maxs)
            continue;
          curr[0] = p;
          for (auto const &m : ev[(E - e) * 256 + want]) {
            int a = int(m.size()) - p;
            if (a < t.lo || a > t.hi)
              continue;
            bool aux = p > 1 && !m.empty() && m[0] == t.idB;
            if (aux && (!index || (t.n == 1 && index == 1)))
              continue;
            if (cut > 1 && count(m.begin(), m.end(), t.idB) > 2 * (p - cut))
              continue;
            W w = curr + m;
            if (aux)
              extra.push_back(std::move(w));
            else
              normal.emplace_back(grade(w), std::move(w));
          }
        }
        return;
      }
      int need = q + 1 - int(curr.size());
      for (int i = start; i < int(t.letters[1].size()); i++) {
        auto &g = t.letters[1][i];
        if (e + need * g.e +
                (leading ? (cut > 1 ? 4 : 2) * max(0, t.lo + cut) : 0) >
            E)
          break;
        curr.push_back(i);
        self(self, i + 1, e + g.e, s + g.s);
        curr.pop_back();
      }
    };
    exterior(exterior, 0, 0, 0);
    main = normal.size();
    words.reserve(main + extra.size());
    if (leading) {
      // Group equal commuting words together in each grade.
      sort(normal.begin(), normal.end(), [&](auto const &a, auto const &b) {
        if (a.first != b.first)
          return a.first < b.first;
        int k = a.second.compare(q + 1, W::npos, b.second, q + 1, W::npos);
        return k != 0 ? k < 0 : a.second < b.second;
      });
    } else
      sort(normal.begin(), normal.end());
    for (auto &[g, w] : normal) {
      degree.push_back(g);
      words.push_back(std::move(w));
    }
    sort(extra.begin(), extra.end(),
         [](auto const &a, auto const &b) { return a[0] > b[0]; });
    for (auto &w : extra)
      words.push_back(std::move(w));
    cerr << "row " << q << " " << main << " " << extra.size() << " " << peak()
         << " " << elapsed() << endl;
    if (index) {
      ids.reserve(words.size());
      for (int i = 0; i < int(words.size()); ++i)
        require(ids.emplace(words[i], i).second);
    }
    for (int i = 0; i < int(words.size()); i++) {
      W const &w = words[i];
      bool aux = i >= main;
      if (index == 2 && !aux)
        continue;
      int step = linear ? 0 : t.hi - signed_degree(w);
      int cap = w[0] - cut - int(aux);
      for (int j = 1; j < int(w.size()); j++) {
        if (aux && j == q + 1)
          continue;
        if (cut > 1) {
          // A pole drop can remove at most two B factors. Account for
          // the one just canceled and the possible B being differentiated.
          int bs = count(w.begin() + q + 1, w.end(), t.idB);
          int budget = 2 * cap - bs + int(aux) + int(j > q && w[j] == t.idB);
          if (budget >= 0)
            t.ask((j <= q) + 2 * int(aux), w[j], step, budget);
        } else
          t.ask((j <= q) + 2 * int(aux), w[j], step, cap);
      }
    }
  }
  void release() {
    decltype(ids){}.swap(ids);
    vector<W>{}.swap(words);
  }
};

// The auxiliary rows are exactly the output monomials divisible by B at pole
// >1. The first map uses columns from input to output. The second is stored
// transposed. Auxiliary edges decrease the pole before transposing, so their
// graph is acyclic.
struct Arrow {
  Mat columns, auxiliary;
  bool reverse;
  size_t total = 0;
  int main = 0;
  Arrow(Row const &src, Row const &dst, bool rev)
      : reverse(rev), main(rev ? src.main : dst.main) {
    Table &t = src.t;
    columns.resize(rev ? dst.main : src.main);
    auxiliary.resize(dst.words.size() - dst.main);
    auto traverse = [&](Row const &domain, int col, bool aux) {
      W const &raw = domain.words[col];
      W w = raw;
      int q = domain.q;
      int step = linear ? 0 : t.hi - domain.signed_degree(w);
      int den = 1;
      if (aux) {
        require(int(w.size()) >= q + 2 && w[q + 1] == t.idB && w[0] > 1);
        w.erase(q + 1, 1);
        w[0]--;
        den = inverse(7 * int(w[0]));
      }
      vector<pair<int, int>> data;
      auto add = [&](W const &u, int coeff) {
        if (u[0] < cut || (cut > 1 && count(u.begin() + dst.q + 1, u.end(),
                                            t.idB) > 2 * (int(u[0]) - cut)))
          return;

        auto it = dst.ids.find(u);
        if (it == dst.ids.end()) {
          cerr << "missing output " << q << " " << step << " " << int(w[0])
               << " " << u.size() << endl;
          require(false);
        }
        int i = it->second;
        if (aux)
          require(int(dst.words[i][0]) < int(raw[0]));
        else if (i < dst.main)
          require(dst.degree[i] >= src.degree[col]);
        data.emplace_back(i, mod(coeff));
      };
      if (!aux && w[0] > 1 && step > 0 && (!q || w[1] != t.idC)) {
        W u = w;
        --u[0];
        u.insert(1, 1, t.idC);
        add(u, -6 * int(w[0]) - 9);
      }
      for (int j = 1; j < int(w.size());) {
        bool odd = j <= q;
        int type = int(odd) + 2 * int(aux), count = 1;
        if (!odd)
          while (j + count < int(w.size()) && w[j + count] == w[j])
            count++;
        W erased = w;
        erased.erase(j, 1);
        for (auto const &z : t.terms[type][w[j]]) {
          if (z.a + int(z.mon.size()) - int(!odd) > step)
            break;
          if (z.a >= w[0])
            continue;
          W u = erased;
          u[0] -= z.a;
          int s = odd ? (j - 1) : 0;
          int n = q - int(odd);
          for (auto g = z.ex.rbegin(); g != z.ex.rend(); ++g) {
            auto it = lower_bound(u.begin() + 1, u.begin() + 1 + n, *g);
            if (it != u.begin() + 1 + n && *it == *g) {
              s = -1;
              break;
            }
            s += it - u.begin() - 1;
            u.insert(it, *g);
            ++n;
          }
          if (s < 0)
            continue;
          require(n == dst.q);
          for (Byte c : z.mon)
            u.insert(lower_bound(u.begin() + 1 + n, u.end(), c), c);
          add(u, (s % 2 ? -count : count) * z.coeff * den);
        }
        j += count;
      }
      if (!rev) {
        auto &dest = aux ? auxiliary[col - dst.main] : columns[col];
        dest.reserve(data.size());
      }
      sort(data.begin(), data.end());
      for (int i = 0; i < int(data.size());) {
        int r = data[i].first, coeff = 0;
        while (i < int(data.size()) && data[i].first == r)
          coeff += data[i++].second;
        int v = mod(coeff);
        if (!v)
          continue;
        int source = aux ? main + (col - dst.main) : col;
        int target = r;
        if (rev)
          swap(source, target);
        int row = rev ? r : col;
        if ((rev ? r >= dst.main : aux))
          auxiliary[row - dst.main].emplace_back(target, v);
        else
          columns[row].emplace_back(target, v);
        total++;
      }
    };
    for (int i = 0; i < src.main; i++)
      traverse(src, i, false);
    for (int i = dst.main; i < int(dst.words.size()); i++)
      traverse(dst, i, true);
    for (auto *ms : {&columns, &auxiliary})
      for (auto &col : *ms)
        if (col.size() > 8)
          col.shrink_to_fit();
    cerr << "map " << rev << " " << total << " " << peak() << " " << elapsed()
         << endl;
  }
  // Normalized response without expanding the triangular substitutions.
  VI pull(const VI &x) const {
    require(int(x.size()) == main);
    VI u(main + auxiliary.size());
    copy(x.begin(), x.end(), u.begin());
    auto dot = [&](Col const &c) {
      uint64_t a = 0;
      for (auto [i, k] : c)
        a += k * u[i];
      return int(a % prime);
    };
    for (int j = 0; j < int(auxiliary.size()); j++) {
      int i = reverse ? j : int(auxiliary.size()) - 1 - j;
      u[main + i] = dot(auxiliary[i]);
    }
    VI y(columns.size());
    for (int i = 0; i < int(y.size()); i++)
      y[i] = dot(columns[i]);
    return y;
  }
};
// Deterministic implementation checks only. Zero composition follows from
// the scalar differential and its contractible quotient in mixed-normal.md.
void verify(Arrow const &P, Arrow const &Q) {
  uint64_t state = 12345;
  auto randomize = [&](int n) {
    VI v(n);
    for (auto &x : v) {
      state = state * 6364136223846793005ULL + 1442695040888963407ULL;
      x = (state >> 32) % prime;
    }
    return v;
  };
  auto forward = [](Arrow const &a, VI const &x) {
    require(a.columns.size() == x.size());
    VI y(a.main + a.auxiliary.size());
    auto add = [&](Col const &c, int coeff) {
      if (!coeff)
        return;
      for (auto [i, k] : c)
        y[i] = mod(y[i] + k * coeff);
    };
    for (int j = 0; j < int(x.size()); j++)
      add(a.columns[j], x[j]);
    for (int j = 0; j < int(a.auxiliary.size()); j++) {
      int i = a.reverse ? int(a.auxiliary.size()) - 1 - j : j;
      add(a.auxiliary[i], y[a.main + i]);
    }
    y.resize(a.main);
    return y;
  };
  for (int k = 0; k < 3; k++) {
    auto a = randomize(P.columns.size());
    auto c = randomize(Q.columns.size());
    auto y = Q.pull(forward(P, a));
    auto z = P.pull(forward(Q, c));
    for (auto *list : {&y, &z})
      for (int t : *list)
        require(!t);
  }
  cerr << "probes ok " << peak() << " " << elapsed() << endl;
}

struct Block {
  int start, stop;
  VI items;
};

struct Pivot {
  int row, col, multiplier;
  Col linear, elimination;
};

struct System {
  VI const &level;
  VI const &line;
  Mat const &columns, &auxiliary;
  int direction, floor;
  int lower = 0;
  vector<Pivot> pivots;
  VI where;
  vector<Block> blocks;
  System(VI const &l, VI const &r, Arrow const &c, int step, int cutoff)
      : level(l), line(r), columns(c.columns), auxiliary(c.auxiliary),
        direction(step), floor(cutoff), where(l.size(), -1) {}
  // Eliminate equal filtration degrees first. The second map can omit
  // the middle rows already used by the first, since their product is zero.
  void factor(VI &used) {
    vector<uint64_t> data(level.size());
    for (int start = 0; start < int(level.size());) {
      int stop =
          upper_bound(level.begin(), level.end(), level[start]) - level.begin();
      int degree = level[start];
      int a = lower_bound(line.begin(), line.end(), degree) - line.begin();
      int b = upper_bound(line.begin(), line.end(), degree) - line.begin();
      vector<pair<int, int>> order;
      for (int j = a; j < b; j++) {
        int n = 0;
        for (auto [i, v] : columns[j])
          if (i < level.size() && level[i] == degree && !used[i])
            n++;
        if (n)
          order.push_back({n, j});
      }
      sort(order.begin(), order.end());
      Block block{start, stop, {}};
      int base = pivots.size();
      int maxrank = count(used.begin() + start, used.begin() + stop, 0);
      for (auto [n, j] : order) {
        if (int(block.items.size()) == maxrank)
          break;

        int first = stop, last = start;
        for (auto [i, v] : columns[j])
          if (i < level.size() && level[i] == degree && !used[i]) {
            data[i] = v;
            first = min(first, int(i));
            last = max(last, int(i));
          }
        Col log;
        for (int i = first; i <= last; i++) {
          int coeff = data[i] % prime;
          if (!coeff)
            continue;
          if (where[i] < 0) {
            int factor = inverse(coeff);
            Pivot pv{i, j, factor, {}, std::move(log)};
            for (int k = i; k <= last; k++)
              if (data[k] % prime)
                pv.linear.push_back(
                    {k, int(factor * (data[k] % prime) % prime)});
            if (pv.linear.size() > 32)
              pv.linear.shrink_to_fit();
            if (pv.elimination.size() > 32)
              pv.elimination.shrink_to_fit();
            where[i] = pivots.size();
            block.items.push_back(where[i]);
            pivots.push_back(std::move(pv));
            break;
          }
          int id = where[i];
          if (degree >= floor)
            log.push_back({id, coeff});
          last = max(last, int(pivots[id].linear.back().row));
          for (auto [k, v] : pivots[id].linear)
            data[k] += (prime - coeff) * v;
        }
        if (first <= last)
          fill(data.begin() + first, data.begin() + last + 1, 0);
      }
      if (degree >= floor)
        blocks.push_back(std::move(block));
      else {
        lower += pivots.size() - base;
        while (int(pivots.size()) > base) {
          int i = pivots.back().row;
          where[i] = -1;
          used[i] = 1;
          pivots.pop_back();
        }
      }
      if (peak() > 2250)
        throw runtime_error("memory limit");
      if (stop - start >= 2000)
        cerr << "block " << direction << " " << degree << " " << stop - start
             << " " << pivots.size() - base << " " << peak() << " " << elapsed()
             << endl;
      start = stop;
    }
    for (auto const &pv : pivots)
      used[pv.row] = 1;
    if (direction > 0)
      reverse(blocks.begin(), blocks.end());
  }

  // Start with the unused middle coordinates. Solve on chosen columns
  // through all retained degrees, then rank the responses on other columns.
  using Tiny = vector<int16_t>;
  using Wide = vector<uint32_t>;
  template <class Matrix>
  void transfer_tile(VI const &free, int offset, Matrix &resid) {
    int width = free.size();
    vector<Tiny> values(level.size() + auxiliary.size());
    auto relevant = [&](int l) {
      return l >= floor && (direction > 0 ? l <= level[free.back()]
                                          : l >= level[free.front()]);
    };
    for (int i = 0; i < width; i++) {
      values[free[i]].resize(width);
      values[free[i]][i] = 1;
    }
    vector<Tiny> rhs(pivots.size());
    // For a sum of at most 3000 products, 3000*1008^2+1008 fits uint32_t.
    struct Accumulator {
      int count = 0;
      Wide data;
      void add(int factor, Tiny const &src) {
        if (src.empty())
          return;
        int width = src.size();
        if (!count)
          data.assign(width, 0);
        if (count++ == 3000) {
          for (auto &v : data)
            v %= prime;
          count = 1;
        }
        if (factor < 0)
          factor += prime;
        for (int k = 0; k < width; ++k)
          data[k] += factor * src[k];
      }
      bool residue() {
        if (!count)
          return false;
        count = 0;
        bool any = false;
        for (auto &v : data) {
          v %= prime;
          any |= bool(v);
        }
        return any;
      }
      void store(Tiny &out, int gain = 1) {
        if (!residue())
          return;
        if (gain != 1)
          for (auto &v : data)
            v = gain * v % prime;
        out.assign(data.begin(), data.end());
      }
    };
    // Evaluate an auxiliary response only after all the ordinary rows on
    // which it depends have been solved. The strict pole drop ensures this.
    vector<unsigned char> done(auxiliary.size());
    auto value = [&](auto &&self, int i) -> Tiny const & {
      if (i < int(level.size()))
        return values[i];
      int j = i - int(level.size());
      if (done[j])
        return values[i];
      Accumulator tmp;
      for (auto [r, v] : auxiliary[j])
        tmp.add(int(v), self(self, int(r)));
      tmp.store(values[i]);
      done[j] = 1;
      return values[i];
    };
    Accumulator acc;
    for (auto const &block : blocks) {
      if (!relevant(level[block.start]))
        continue;
      for (int id : block.items) {
        auto const &pv = pivots[id];
        for (auto [i, v] : columns[pv.col])
          acc.add(int(v), value(value, i));
        for (auto [i, v] : pv.elimination)
          acc.add(-int(v), rhs[i]);
        acc.store(rhs[id], pv.multiplier);
      }
      for (int i = block.stop - 1; i >= block.start; i--) {
        int id = where[i];
        if (id < 0)
          continue;
        auto const &pv = pivots[id];
        acc.add(-1, rhs[id]);
        for (auto [r, v] : pv.linear)
          if (int(r) != i && where[r] >= 0)
            acc.add(-int(v), values[r]);
        acc.store(values[i]);
      }
      for (int id : block.items)
        Tiny{}.swap(rhs[id]);
    }
    int size = resid.size();
    vector<Wide> compressed(size, Wide(width));
    VI counts(size);
    // Reset the projection for every batch. It combines the same columns
    // in every batch and cannot increase the rank of the response matrix.
    uint64_t state = 12345678912345ULL;
    auto randnext = [&]() {
      state = state * 6364136223846793005ULL + 1442695040888963407ULL;
      return uint32_t(state >> 32);
    };
    VI chosen(columns.size());
    for (auto const &pv : pivots)
      chosen[pv.col] = 1;
    for (int j = 0; j < int(columns.size()); j++) {
      uint32_t r[16], c[16];
      for (int k = 0; k < projection; ++k) {
        r[k] = randnext() % size;
        c[k] = randnext() % (prime - 1) + 1;
      }
      if (!relevant(line[j]))
        continue;
      for (auto [i, v] : columns[j])
        acc.add(int(v), value(value, i));
      if (!acc.residue())
        continue;
      Wide const &row = acc.data;
      for (int k = 0; k < width; k++) {
        int distance = direction * (level[free[k]] - line[j]);
        if (chosen[j])
          require(!row[k]);
        if (distance <= 0)
          require(!row[k]);
      }
      for (int l = 0; l < projection; ++l) {
        auto &dst = compressed[r[l]];
        if (counts[r[l]]++ == 3000) {
          for (auto &v : dst)
            v %= prime;
          counts[r[l]] = 1;
        }
        for (int k = 0; k < width; ++k)
          dst[k] += c[l] * row[k];
      }
    }
    for (int j = 0; j < size; ++j)
      for (int k = 0; k < width; ++k)
        resid[j][offset + k] = compressed[j][k] % prime;
  }
  int transfer(VI const &free, map<int, int> &counts, int stride) {
    int n = free.size();
    if (!n)
      return 0;
#ifdef MIXED_PANEL
    require(peak() + 2LL * n * (n + 64) / (1 << 20) < 2300);
    vector<uint16_t> storage(int64_t(n + 64) * n);
    vector<uint16_t *> matrix(n + 64);
    for (int i = 0; i < n + 64; i++)
      matrix[i] = storage.data() + int64_t(i) * n;
#else
    vector<Tiny> matrix(n + 64, Tiny(n));
#endif
    for (int j = 0; j < n; j += tile_size) {
      VI part(free.begin() + j, free.begin() + min(n, j + tile_size));
      transfer_tile(part, j, matrix);
      cerr << "tile " << direction << " " << j << " " << n << " " << peak()
           << " " << elapsed() << endl;
    }
#ifdef MIXED_PANEL
    if (direction < 0)
      for (auto row : matrix)
        reverse(row, row + n);
    auto indices = mixed_panel::pivots<prime>(storage, n + 64, n);
    for (int j : indices)
      counts[level[free[direction > 0 ? j : n - 1 - j]] / stride]++;
    int rank = indices.size();
#else
    if (direction < 0)
      for (auto &row : matrix)
        reverse(row.begin(), row.end());
    vector<Tiny> piv(n);
    int rank = 0;
    for (auto &line : matrix) {
      Wide v(line.begin(), line.end());
      int count = 0;
      for (int j = 0; j < n; ++j) {
        int a = v[j] % prime;
        if (!a)
          continue;
        if (piv[j].empty()) {
          Tiny b(n - j);
          int inv = inverse(a);
          for (int k = j; k < n; ++k)
            b[k - j] = (v[k] % prime) * inv % prime;
          piv[j] = std::move(b);
          rank++;
          counts[level[free[direction > 0 ? j : n - 1 - j]] / stride]++;
          break;
        }
        if (count++ == 3000) {
          for (auto &u : v)
            u %= prime;
          count = 1;
        }
        const auto &src = piv[j];
        for (int k = j + 1; k < n; ++k)
          v[k] += (prime - a) * src[k - j];
      }
    }
#endif
    cerr << "rank " << direction << " " << rank << " " << peak() << " "
         << elapsed() << endl;
    return rank;
  }
};

int main(int argc, char **argv) {
  ios::sync_with_stdio(false);
  cin.tie(nullptr);
  if (argc >= 3) {
    linear = string(argv[1]) == "--linear-pole";
    leading = linear || string(argv[1]) == "--leading-pole";
  }
  if (leading || (argc >= 3 && string(argv[1]) == "--from-pole")) {
    cut = stoi(argv[2]);
    argc -= 2;
    argv += 2;
  }
  require(argc >= 8);
  int T = stoi(argv[1]), n = stoi(argv[2]), lo = stoi(argv[4]),
      method = stoi(argv[7]);
  require(0 <= method && method <= 3 && 1 <= stoi(argv[6]) &&
          stoi(argv[6]) < 32);
  require(cut >= 1 && cut <= stoi(argv[6]));
  if (leading)
    require(((n >= 8 && method == 2) || (n >= 5 && method == 3)) &&
            cut == stoi(argv[6]));
  else
    require(cut == 1 || n == 1);
  Table table(T, n, stoi(argv[3]), lo, stoi(argv[5]), stoi(argv[6]), method);
  Row A(table, 0), B(table, 1), C(table, 2);
  if (argc == 8) {
    table.output();
    return 0;
  }
  tile_size = stoi(argv[8]);
  projection = argc > 9 ? stoi(argv[9]) : 8;
  require(tile_size > 0 && projection > 0 && projection <= 16);
  int stride = 32;
  for (int i = 0; i < (leading ? 2 : method); i++)
    stride *= 16;
  table.read();
  Arrow P(A, B, false);
  A.release();
  Arrow Q(B, C, true);
  B.release();
  C.release();
  verify(P, Q);
  const array<VI, 3> degrees = {std::move(A.degree), std::move(B.degree),
                                std::move(C.degree)};
  VI used(degrees[1].size());
  int floor = 0;
  System incoming(degrees[1], degrees[0], P, 1, floor);
  System outgoing(degrees[1], degrees[2], Q, -1, floor);
  outgoing.factor(used);
  incoming.factor(used);
  VI free;
  for (int i = 0; i < int(used.size()); i++)
    if (!used[i])
      free.push_back(i);
  for (int i : free)
    require(degrees[1][i] >= floor);
  cout << T << " " << n;
  for (auto const &v : degrees)
    cout << " " << v.size();
  cout << " " << incoming.lower + incoming.pivots.size() << " "
       << outgoing.lower + outgoing.pivots.size() << " " << free.size()
       << flush;
  cerr << "unpaired " << free.size() << " peak " << peak() << " " << elapsed()
       << endl;
#ifdef MIXED_PANEL
  constexpr int transfer_limit = 25000;
#else
  constexpr int transfer_limit = 11500;
#endif
  if (peak() > 2450 || free.size() > transfer_limit)
    throw runtime_error("transfer too large for this replay");
  map<int, int> dim, inc, out;
  for (int v : degrees[1])
    dim[v / stride]++;
  for (auto const &pv : incoming.pivots)
    inc[degrees[1][pv.row] / stride]++;
  for (auto const &pv : outgoing.pivots)
    out[degrees[1][pv.row] / stride]++;
  int side = argc > 10 ? stoi(argv[10]) : 0;
  int a = side >= 0 ? incoming.transfer(free, inc, stride) : 0;
  int b = side <= 0 ? outgoing.transfer(free, out, stride) : 0;
  require(a + b <= int(free.size()));
  cout << " " << a << " " << b << " " << int(free.size()) - a - b << "\n";
  for (auto [j, v] : dim) {
    require(inc[j] + out[j] <= v);
    cout << "level " << j + lo << " " << v << " " << inc[j] << " " << out[j]
         << " " << v - inc[j] - out[j] << "\n";
  }
}

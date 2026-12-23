// Relative coefficients in the symmetric powers of the standard doublet.
// The included header is made from planar-chains.cpp, with its driver omitted.
#include "plane-library.hpp"

static void spectator(Chains &group, int m) {
  group.dimension = 0;
  check(m > 0 && m <= 23);
  for (auto &[p, b] : group.blocks) {
    auto &s = b.sh;
    s.pieces.push_back(get_fibre(m, 1));
    s.degrees.push_back(char(m));
    for (int &c : s.capacity)
      c += m;
    s.capacity.push_back(0);
    check(s.capacity.front() < 80);
    array<int64_t, 161> counts{}, next{};
    counts[80] = 1;
    for (auto *f : s.pieces) {
      next.fill(0);
      for (int k = 1; k < 160; k++)
        if (counts[k])
          for (auto &a : f->sub) {
            check(0 < k + a.weight && k + a.weight < 160);
            next[k + a.weight] += counts[k];
            check(next[k + a.weight] < (1ll << 40));
          }
      counts = next;
    }
    check(counts[80] >= counts[82] && counts[80] < (1ll << 31));
    s.dim = int(counts[80] - counts[82]);
    s.zero = int(counts[80]);
    group.dimension += s.dim;
  }
}

// Fix the last label to the lowest monomial of the doublet power.
static vector<Word> selected(Evaluation &eval, int m) {
  auto &sh = eval.sh;
  Word word{};
  vector<Word> candidates;
  auto all = [&](auto &&self, int i, int k, int weight) -> void {
    if (abs(weight - m) > sh.capacity[i] - m)
      return;
    if (i == int(sh.pieces.size()) - 1) {
      check(weight == m && k == int(sh.degrees.size()) - 1);
      candidates.push_back(word);
      return;
    }
    const auto *f = sh.pieces[i];
    for (auto &a : f->sub) {
      copy_n(a.cols.begin(), f->m, word.begin() + k);
      self(self, i + 1, k + f->m, weight + a.weight);
    }
  };
  all(all, 0, 0, 0);
  mt19937 rng(13);
  for (int i = int(candidates.size()); i > 1; i--)
    swap(candidates[i - 1], candidates[rng() % i]);
  Rank rank(sh.dim);
  vector<Word> out;
  for (const auto &a : candidates) {
    auto v = eval(a);
    vector<uint32_t> col(v, v + sh.dim);
    if (rank.add(col))
      out.push_back(a);
    if (rank.total == sh.dim)
      break;
  }
  check(rank.total == sh.dim);
  return out;
}

struct Target {
  int offset;
  Evaluation eval;
  Target(int k, const Shape &s) : offset(k), eval(s) {}
};

static int pairing(int m, int i) {
  check(i >= 0 && i <= m && binom[m][i] != 0);
  return red((i % 2 ? -1 : 1) * inverse[binom[m][i]]);
}

static void calculation(int W, int n, int low, int high) {
  map<int, Chains> source;
  map<int, Chains> target;
  map<pair<int, Profile>, Target> tests;
  int length = 0, width = 0;
  for (int m = low; m <= high; m++) {
    int r = W - 4 + m;
    auto &s = source.try_emplace(m, r, n).first->second;
    auto &t = target.try_emplace(m, r, n - 1).first->second;
    spectator(s, m);
    spectator(t, m);
    length += s.dimension;
    for (auto *b : t.ordered(false)) {
      auto profile = b->sh.degrees;
      profile.pop_back();
      check(tests.try_emplace(make_pair(m, profile), width, b->sh).second);
      width += b->sh.dim;
    }
  }
  check(width < 30000);
  Stream rank(width);
  int columns = 0;
  for (auto &[m, F] : source) {
    for (auto *b : F.ordered(false)) {
      Evaluation eval(b->sh);
      auto d = b->sh.degrees;
      d.pop_back();
      for (auto &w : selected(eval, m)) {
        columns++;
        vector<uint32_t> col(width);
        auto emit = [&](int k, Profile const &p, Word const &z, int mult) {
          auto it = tests.find({k, p});
          if (it == tests.end())
            return;
          auto &A = it->second;
          auto t = A.eval(z);
          for (int x = 0; x < A.eval.sh.dim; x++)
            col[x + A.offset] += red(mult) * t[x];
        };
        for (int j = 0; j < n; j++) {
          // Bracketing two exterior slots, with the fusion inserted last
          // and then sorted back to increasing binary degree.
          for (int k = j + 1; k < n; k++) {
            int c = int(w[j]) * d[k] - int(w[k]) * d[j];
            if (!c)
              continue;
            int h = d[j] + d[k] - 2, v = w[j] + w[k] - 1;
            check(0 <= v && v <= h);
            Word z{};
            Profile p(n - 1, ' ');
            int pos = 0;
            for (int i = 0; i < n; i++)
              if (i != j && i != k) {
                z[pos] = w[i];
                p[pos++] = d[i];
              }
            while (pos &&
                   (p[pos - 1] > h || (p[pos - 1] == h && z[pos - 1] > v))) {
              p[pos] = p[pos - 1];
              z[pos] = z[pos - 1];
              pos--;
            }
            if (pos && p[pos - 1] == h && z[pos - 1] == v)
              continue;
            p[pos] = char(h);
            z[pos] = v;
            z[n - 1] = w[n];
            emit(m, p, z, ((j + k + pos) & 1) ? -c : c);
          }
          // The positive Lie algebra acts on an output polynomial of
          // degree k, raising it to m. Dualize with the invariant pairing.
          int D = d[j], k = m - D + 2;
          if (k < low)
            continue;
          int i = w[n], a = w[j], u = m + 1 - a - i;
          if (u < 0 || u > k)
            continue;
          int c = red(int64_t(a * k - D * u) * pairing(m, i) *
                      inverse[pairing(k, k - u)] * (j % 2 ? -1 : 1));
          if (!c)
            continue;
          auto p = d;
          p.erase(j, 1);
          auto z = w;
          for (int l = j; l < n - 1; l++)
            z[l] = w[l + 1];
          z[n - 1] = k - u;
          z[n] = 0;
          emit(k, p, z, c);
        }
        for (auto &u : col)
          u %= prime;
        if (width)
          rank.add(col.data());
      }
    }
  }
  rank.flush();
  check(columns == length);
  cout << "weight " << W << " jet " << low << " " << high << " degree " << n
       << " dimensions " << length << " " << width << " rank " << rank.rank
       << endl;
}

int main(int argc, char **argv) {
  check(std::fegetround() == FE_TONEAREST && prime == 251);
  translations = 0;
  tables();
  check(argc == 5);
  int W = stoi(argv[1]), n = stoi(argv[2]), low = stoi(argv[3]),
      high = stoi(argv[4]);
  check(W >= 8 && W <= 16 && n >= 2 && n <= 6 && low >= 1 && high >= low &&
        high <= 23);
  calculation(W, n, low, high);
}

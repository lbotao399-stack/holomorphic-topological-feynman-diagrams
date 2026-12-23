// Seventh-order scalar complex with two levels of residual transfer.
#include "seventh-border.hpp"
#define REGULAR_LIBRARY
#include "regular.cpp"
struct Seventh : Transfer {
  bool nested, shortRows = false, byLength = false;
  int cutoff, positive, partitioned, blockLimit = 0, fullSide = 0;
  bool finalSide(int u) const { return !fullSide || (u == 0 ? fullSide > 0 : fullSide < 0); }
  int64_t cap;
  map<array<int, 3>, array<int, 3>> details;
  auto &cell(Cell &c) { return details[{c.L, -c.p, c.b}]; }
  Word shape(Word const &w) const {
    Word out;
    if (partitioned) {
      if (!w[0])
        out += char16_t(1);
      for (int i = 1; i < int(w.size()); i++)
        if (kind(w[i]) == Y)
          out += char16_t(iw(w[i]));
      sort(out.begin(), out.end());
    }
    return out;
  }
  array<int, 2> extra(Word const &w) const {
    int s = -(cutoff == 0 && !w[0]), t = 0;
    for (int i = 1; i < int(w.size()); i++) {
      if (kind(w[i]) == Y)
        s -= max(0, iv(w[i]) - cutoff);
      else if (iw(w[i]))
        t++;
    }
    return {s, positive * t};
  }
  Mat diagonal(Basis const &a, Basis const &b, Profile r) const {
    Mat out(a.size());
    unordered_map<u16string_view, int> ids;
    ids.reserve(b.size());
    for (int j = 0; j < int(b.size()); j++)
      ck(ids.emplace(b[j], j).second);
    Diagonal diag{r};
    for (int j = 0; j < int(a.size()); j++) {
      int g = db(a[j]);
      auto e = extra(a[j]);
      diag(a[j], [&](Word const &w, int c) {
        int h = db(w);
        ck(h >= g);
        if (h != g)
          return;
        auto f = extra(w);
        ck(f >= e);
        if (f != e)
          return;
        auto it = ids.find(w);
        ck(it != ids.end());
        out[j].emplace_back(it->second, c);
      });
      combine(out[j]);
    }
    return out;
  }
  Seventh(Profile p, int direct, int depth, int64_t limit, int cut, int pos, int parts,
          int first, int last)
      : nested(depth), cutoff(cut), positive(pos), partitioned(parts), cap(limit) {
    byLength = depth == 2;
    rf = p;
    fullSide = direct;
    side = byLength ? 0 : direct;
    lowerD = first;
    upperD = last;
    ck(p.basic && p.mode == 0 && abs(direct) <= 1 &&
       (depth == 0 || depth == 1 || depth == 2));
    ck(cut >= 0 && pos >= 0 && pos <= 1 && parts >= 0 && parts <= 1);
    ck(first >= 0 && first <= last && last <= 20);
    ck((first == 0 && last == 20) || (p.lo == p.hi && p.pmin == p.pmax));
    ck(limit >= 0 && limit < 900000000LL);
    using Block = tuple<int, int, int, Word>;
    map<pair<Block, array<int, 2>>, array<Basis, 3>> data;
    for (int i = 0; i < 3; i++) {
      auto r = rf;
      r.n += i - 1;
      r.h -= i - 1;
      auto b = make_unique<Builder>(r);
      int sum = 0;
      for (auto &w : b->words) {
        int h = db(w);
        if (h < first || h > last)
          continue;
        Block key{signedlen(w, r.n), -max(1, int(w[0])), h, shape(w)};
        data[{key, extra(w)}][i].push_back(std::move(w));
        sum++;
      }
      basis[i].reserve(sum);
      levels[i].reserve(sum);
    }
    Block prior;
    int gp = -1;
    for (auto &[key, rows] : data) {
      auto &[len, pp, h, shape] = key.first;
      if (gp == -1 || prior != key.first)
        gp++;
      prior = key.first;
      Cell c;
      c.radial = 0;
      c.L = len;
      c.p = -pp;
      c.b = h;
      c.gp = gp;
      for (int i = 0; i < 3; i++) {
        c.offset[i] = N[i];
        c.size[i] = rows[i].size();
        N[i] += c.size[i];
        for (auto &w : rows[i]) {
          levels[i].push_back(cells.size());
          basis[i].push_back(std::move(w));
        }
      }
      cells.push_back(std::move(c));
    }
    for (int i = 0; i < 3; i++)
      ck(N[i] < (1 << 24));
    for (int u = 0; u < 2; u++)
      chosen[u].resize(N[2 * u]);
    cout << "dims " << N[0] << " " << N[1] << " " << N[2] << endl;
  }
#include "seventh-nested.hpp"
#include "seventh-length.hpp"
  int flatGain(int u, int width) {
    int n = free.size();
    if (!n)
      return 0;
    ck(n < 27500);
    Tiny a(int64_t(n + 64) * n);
    vector<Byte *> r(n + 64);
    for (int j = 0; j < n + 64; j++)
      r[j] = a.data() + int64_t(j) * n;
    for (int i = 0; i < n; i += width) {
      tile(u, i, min(width, n - i), r);
      cerr << "tile " << u << " " << i << " " << n << " " << peak() << " " << elapsed()
           << endl;
      ck(peak() < 2500);
    }
    if (u)
      for (auto row : r)
        reverse(row, row + n);
    auto cols = outerPivots(a, n + 64, n);
    for (int j : cols) {
      auto &c = cells[levels[1][free[u ? n - 1 - j : j]]];
      counts[c.L][1 + u]++;
      cell(c)[1 + u]++;
    }
    return int(cols.size());
  }
  void compute(int width) {
    factorWith([&](Basis const &a, Basis const &b, Profile r) { return diagonal(a, b, r); },
               cap);
    for (auto &c : cells) {
      auto &z = cell(c);
      z[0] += c.size[1];
      z[1] += c.ranks[0];
      z[2] += c.ranks[1];
    }
    if (!free.empty()) {
      if (side == 1)
        Basis{}.swap(basis[2]);
      if (side == -1)
        Basis{}.swap(basis[0]);
      for (int u = 0; u < 2; u++)
        if (want(u)) {
          all[u].resize(N[2 * u]);
          generate(u, byLength && !finalSide(u));
        }
      if (!fullSide)
        probes();
      for (auto &z : basis)
        Basis{}.swap(z);
      if (nested)
        prepareBlocks(width);
    }
    if (byLength && !free.empty())
      prepareLengths(width);
    if (byLength && fullSide) {
      for (int u = 0; u < 2; u++)
        if (!finalSide(u)) {
          Packed{}.swap(all[u]);
          Packed{}.swap(aux[u]);
          V{}.swap(chosen[u]);
          for (auto &c : cells)
            vector<Step>{}.swap(c.steps[u]);
          for (auto &r : blocks)
            r.sub[u] = Border{};
          for (auto &r : lengths)
            r.sub[u] = Border{};
        }
    }
    int q[2] = {0, 0};
    for (int u = 0; u < 2; u++)
      if (finalSide(u))
        q[u] = byLength ? lengthGain(u, width)
                        : (nested ? nestedGain(u, width) : flatGain(u, width));
    cout << "extra " << q[0] << " " << q[1] << " remain " << int(free.size()) - q[0] - q[1]
         << endl;
    if (!byLength)
      for (auto &[a, c] : details)
        if (c[0]) {
          int left = c[0] - c[1] - c[2];
          ck(left >= 0);
          if (left)
            cout << "part " << a[0] << " " << -a[1] << " " << a[2] << " " << c[0] << " "
                 << c[1] << " " << c[2] << " " << left << endl;
        }
    for (auto &[l, c] : counts) {
      int left = c[0] - c[1] - c[2];
      ck(left >= 0);
      cout << "level " << l << " " << c[0] << " " << c[1] << " " << c[2] << " " << left
           << endl;
    }
  }
};
#ifndef SEVENTH_LIBRARY
int main(int argc, char **argv) {
  ck(argc >= 6 && argc <= 19);
  auto arg = [&](int i, int d) { return argc > i ? stoi(argv[i]) : d; };
  Profile p = {arg(1, 9), arg(2, 7),  arg(3, 8), arg(4, -7), arg(5, 8),
               arg(6, 1), arg(7, 40), 0,         true};
  ck(p.lo <= p.hi && p.pmin >= 1 && p.pmin <= p.pmax && p.pmax <= 40);
  int width = arg(9, 192);
  ck(width > 0 && width <= 1024);
  for (int i = 1; i < 96; i++)
    invs[i] = inv(i);
  Seventh d(p, arg(8, 0), arg(10, 1), arg(11, 60000000), arg(12, 0), arg(13, 1), arg(14, 1),
            arg(15, 0), arg(16, 20));
  d.blockLimit = arg(17, 0);
  ck(d.blockLimit >= 0);
  ck(arg(18, 0) == 0 || arg(18, 0) == 1);
  d.shortRows = arg(18, 0);
  d.compute(width);
  cerr << "end " << peak() << " " << elapsed() << endl;
}
#endif

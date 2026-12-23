#pragma once
#include "../noncurrent/matrix.hpp"
#ifdef NDEBUG
#error "Enable assertions"
#endif
#if defined(__aarch64__) && !defined(SCALAR)
#include <arm_neon.h>
#endif
using Vec = array<int, 5>;
inline int dot(const Vec &x, const Vec &y) {
  return md(inner_product(x.begin(), x.end(), y.begin(), 0));
}
inline Vec lin(const Vec &x, const Vec &y, int s = 1, int t = 1) {
  Vec a;
  for (int i = 0; i < 5; i++)
    a[i] = md(s * x[i] + t * y[i]);
  return a;
}
inline int sign(int i) { return 1 - 2 * (i & 1); }
struct Wave {
  Vec p{}, u{};
};
using Waves = array<Wave, 16>;
struct Shape {
  int vectors, forms;
  int h() const { return vectors; }
  int r() const { return forms; }
  int k() const { return h() + r() + 1; }
  int m() const { return h() + 2 * r() + 2; }
  auto operator<=>(const Shape &) const = default;
  friend ostream &operator<<(ostream &o, const Shape &g) {
    return o << g.h() << " " << g.r();
  }
};
Waves sample(const Shape &g) {
  Waves w;
  for (int i = 0; i < g.k(); i++) {
    if (i < g.k() - 1) {
      for (int &v : w[i].p)
        v = gen() % P;
      w[g.k() - 1].p = lin(w[g.k() - 1].p, w[i].p, 1, -1);
    }
    for (int &v : w[i].u)
      v = gen() % P;
    if (i < g.h()) {
      auto &x = w[i];
      for (int j = 0; j < 5; j++)
        if (x.p[j]) {
          x.u[j] = md(x.u[j] - dot(x.p, x.u) * inv(x.p[j]));
          break;
        }
      assert(!dot(x.p, x.u));
    }
  }
  return w;
}
struct Logs {
  Byte L[P]{}, E[16]{};
  Logs() {
    L[0] = 255;
    int b = 1;
    for (int i = 0; i < 16; i++) {
      L[b] = i;
      E[i] = b;
      b = md(b * 3);
    }
    assert(b == 1);
  }
} logs;
struct Lane {
  alignas(16) Byte v[W];
};
struct Move {
  array<uint16_t, 3> masks;
  array<uint8_t, 8> pairs;
  auto operator<=>(const Move &) const = default;
};

struct Term {
  uint16_t id[11];
  uint8_t factor;
};
using Column = vector<Term>;
struct Minor {
  int msk, order, slot[5], cut[5];
};
struct Basis : Shape {
  vector<Column> cols;
  vector<Minor> minors;
  vector<int> positions;
  vector<Lane> tab;
  vector<Row> perms;
  set<uint64_t> marked;
  Basis(const Shape &g) : Shape(g) {
    assert(m() <= 15 && h() >= 0 && h() <= 6 && r() >= 1 && r() <= 4);
    positions.assign(1 << m(), -1);
    tab.resize(m() * h());
    for (int i = 0; i <= 5; i++)
      for (int mask = 0; mask < (1 << m()); mask++)
        if (__builtin_popcount(mask) == i) {
          positions[mask] = int(minors.size());
          Minor v{};
          v.msk = mask;
          v.order = i;
          for (int b = mask, j = 0; b; b &= b - 1, j++) {
            int z = __builtin_ctz(b);
            v.slot[j] = z;
            v.cut[j] = positions[mask ^ (1 << z)];
          }
          minors.push_back(v);
          if (i == 5) {
            positions[mask] = int(tab.size());
            tab.emplace_back();
          }
        }
    Row a(m());
    iota(a.begin(), a.end(), 0);
    do {
      do {
        for (int i = h(); i < k(); i++)
          a[i + 1 + r()] = a[i] + 1 + r();
        perms.push_back(a);
      } while (next_permutation(a.begin() + h(), a.begin() + h() + r()));
    } while (next_permutation(a.begin(), a.begin() + h()));
  }
  void load(const Waves &w, int lane) {
    Vec labels[16];
    for (int i = 0; i < k(); i++)
      labels[i] = w[i].p;
    for (int i = h(); i < k(); i++)
      labels[i + 1 + r()] = w[i].u;
    for (int i = 0; i < h(); i++)
      for (int j = 0; j < m(); j++)
        tab[i * m() + j].v[lane] = logs.L[dot(w[i].u, labels[j])];
    int minor[65536];
    minor[0] = 1;
    int out = m() * h(), at = 0;
    for (auto const &v : minors) {
      if (!v.order) {
        at++;
        continue;
      }
      int s = 0;
      for (int j = 0; j < v.order; j++)
        s += sign(v.order + j + 1) * minor[v.cut[j]] *
             labels[v.slot[j]][v.order - 1];
      minor[at++] = md(s);
      if (v.order == 5)
        tab[out++].v[lane] = logs.L[md(s)];
    }
  }
  bool generate() {
    int labels[24]{}, u[16]{};
    // Multiplicities of momenta followed by two-form potentials.
    for (int i = 0; i < m(); i++)
      u[i] = 1 + (i < h());
    if (h() == 6) {
      // Include the extreme partitions of the five excess derivatives.
      int spot = gen() % k(), fixed = gen() % 10;
      for (int a = m(); a < 15; a++)
        u[fixed < 5 && a - m() <= fixed ? spot : gen() % k()]++;
    } else
      for (int a = m(); a < 15; a++)
        u[gen() % k()]++;
    Row priority(k());
    iota(priority.begin(), priority.end(), 0);
    for (int t = priority.size() - 1; t > 0; t--)
      swap(priority[t], priority[gen() % (t + 1)]);
    if (gen() % 4)
      stable_sort(priority.begin(), priority.end(),
                  [&](int i, int j) { return u[i] > u[j]; });
    for (int i = k(); i < m(); i++)
      priority.push_back(i);
    if (h() == 6 && gen() % 2) {
      for (int i = int(priority.size()) - 1; i > 0; --i)
        swap(priority[i], priority[gen() % (i + 1)]);
    }
    int fill[12]{}, masks[12]{};
    int prefer = gen() % 10;
    for (int i : priority) {
      for (int a = 0; a < u[i]; a++) {
        int opts[32], nr = 0;
        for (int j = 0; j < 3 + h(); j++) {
          if (fill[j] >= (j < 3 ? 5 : 1) || (masks[j] & (1 << i)) || j == 3 + i)
            continue;
          if (prefer && i >= k() && j < 3 &&
              (masks[j] & (1 << (i - 1 - r())))) {
            nr = 0;
            opts[nr++] = j;
            break;
          }
          for (int z = 0; z < (j < 3 ? 5 : 1) - fill[j]; z++)
            opts[nr++] = j;
        }
        if (!nr)
          return false;
        int j = opts[gen() % nr];
        masks[j] |= 1 << i;
        labels[(j < 3 ? 5 * j : 12 + j) + fill[j]++] = i;
      }
    }
    // When p and its potential share a determinant they enter as a wedge.
    // In every other slot explicitly antisymmetrize their two labels.
    int swaps[6], nr = 0;
    for (int i = h(); i < k(); i++) {
      int p = -1;
      for (int z = 0; z < 15 + h(); z++)
        if (labels[z] == i) {
          if (p == -1)
            p = z;
          if (z < 15 && (masks[z / 5] & (1 << (i + 1 + r())))) {
            p = -2;
            break;
          }
        }
      if (p >= 0)
        swaps[nr++] = p;
    }
    // Exterior vector slots and unmarked forms alternate independently.
    vector<pair<Move, int>> seq;
    for (auto const &a : perms) {
      int sg = 1;
      for (int i = 0; i < k(); i++)
        for (int j = 0; j < i; j++)
          if (a[j] > a[i])
            sg = -sg;
      for (int z = 0; z < (1 << nr); z++) {
        int l[24];
        for (int j = 0; j < 15 + h(); j++)
          l[j] = a[labels[j]];
        for (int j = 0; j < nr; j++)
          if (z & (1 << j)) {
            int p = swaps[j];
            int t = int(find(l, l + 15 + h(), l[p] + 1 + r()) - l);
            assert(t < 15 + h());
            swap(l[p], l[t]);
          }
        int s = sg * sign(__builtin_popcount(z));
        Move move{};
        for (int j = 0; j < 15; j++) {
          auto &ms = move.masks[j / 5];
          if (ms & (1 << l[j])) {
            s = 0;
            break;
          }
          s *= sign(__builtin_popcount(ms >> (1 + l[j])));
          ms |= 1 << l[j];
        }
        if (!s)
          continue;
        sort(move.masks.begin(), move.masks.end());
        for (int i = 0; i < h(); i++)
          move.pairs[a[i]] = l[15 + i];
        seq.push_back({move, s});
      }
    }
    sort(seq.begin(), seq.end());
    Column c;
    uint64_t id = 0;
    int norm = 0;
    for (size_t i = 0; i < seq.size();) {
      int s = 0;
      size_t j = i;
      while (j < seq.size() && seq[i].first == seq[j].first)
        s += seq[j++].second;
      auto &t = seq[i].first;
      i = j;
      s = md(s);
      if (!s)
        continue;
      if (!norm)
        norm = inv(s);
      Term item{};
      for (int k = 0; k < 3; k++)
        item.id[k] = positions[t.masks[k]];
      for (int k = 0; k < h(); k++)
        item.id[k + 3] = k * m() + t.pairs[k];
      item.factor = logs.L[md(s * norm)];
      for (int k = 0; k < h() + 3; k++)
        id = id * 1000003 + item.id[k];
      id = id * 1000003 + item.factor;
      c.push_back(item);
    }
    if (c.size() > 4095 || c.empty() || !marked.insert(id).second)
      return false;
    cols.push_back(std::move(c));
    return true;
  }
  template <int H>
  void eval(int scale, const int *mult, Matrix &res, int offset, int begin,
            int count) {
    assert(h() == H);
    for (auto const &c : cols) {
      alignas(16) unsigned short sums[W]{};
      assert(c.size() <= 4095);
#if defined(__aarch64__) && !defined(SCALAR)
      auto lut = vld1q_u8(logs.E);
      uint16x8_t acc[W / 8]{};
      for (auto const &t : c) {
        for (int j = 0; j < W / 16; j++) {
          auto sum = vdupq_n_u8(t.factor);
          for (int i = 0; i < H + 3; i++)
            sum = vqaddq_u8(sum, vld1q_u8(tab[t.id[i]].v + j * 16));
          auto ite = vorrq_u8(vandq_u8(sum, vdupq_n_u8(15)),
                              vceqq_u8(sum, vdupq_n_u8(255)));
          auto values = vqtbl1q_u8(lut, ite);
          acc[2 * j] = vaddw_u8(acc[2 * j], vget_low_u8(values));
          acc[2 * j + 1] = vaddw_high_u8(acc[2 * j + 1], values);
        }
      }
      for (int k = 0; k < W / 8; k++)
        vst1q_u16(sums + 8 * k, acc[k]);
#else
      for (auto const &t : c)
        for (int j = 0; j < count; j++) {
          int s = t.factor;
          bool zero = false;
          for (int i = 0; i < H + 3; i++) {
            int v = tab[t.id[i]].v[j];
            if (v == 255) {
              zero = true;
              break;
            }
            s += v;
          }
          if (!zero)
            sums[j] += logs.E[s % 16];
        }
#endif
      for (int j = 0; j < count; j++) {
        auto &v = res.a[offset][begin + j];
        v = md(v + scale * mult[j] * sums[j]);
      }
      offset++;
    }
  }
  void eval(int scale, const int *mult, Matrix &res, int offset, int begin,
            int count) {
#define CASE(x)                                                                \
  case x:                                                                      \
    eval<x>(scale, mult, res, offset, begin, count);                           \
    break;
    switch (h()) {
      CASE(0) CASE(1) CASE(2) CASE(3) CASE(4) CASE(5) CASE(6) default : abort();
    }
#undef CASE
  }
  void evaluate(Matrix &a, int begin, int len) {
    int mult[W];
    fill(mult, mult + W, 1);
    Waves w[W];
    for (int j = 0; j < len; j++) {
      w[j] = sample(*this);
      load(w[j], j);
    }
    eval(1, mult, a, 0, begin, len);
    // The sum with the marked slot exchanged kills alternating currents.
    for (int j = 0; j < len; j++) {
      swap(w[j][h()], w[j][h() + r()]);
      load(w[j], j);
    }
    eval(1, mult, a, 0, begin, len);
  }
  void build(int dim) {
    int aim = dim * 7 / 5 + 32, prev = -1;
    if (h() == 6)
      aim = 21000;
    int run = 0;
    while (int(cols.size()) < dim) {
      ++run;
      assert(run <= 25);
      int begin = int(cols.size());
      int stop = 0;
      for (; int(cols.size()) < aim && stop < max(100, (aim - begin) * 25);
           stop++)
        generate();
      if (h() == 6 && !begin)
        stable_sort(cols.begin(), cols.end(),
                    [](const Column &x, const Column &y) {
                      return x.size() < y.size();
                    });
      int n = int(cols.size());
      if (n == begin) {
        cerr << "stuck " << *this << " at " << n << "/" << dim << endl;
        abort();
      }
      const int trials = dim + (r() == 1 ? 128 : 5);
      Matrix a(n, trials);
      for (int l = 0; l < trials; l += W) {
        int len = min(W, trials - l);
        evaluate(a, l, len);
      }
      Matrix b(trials, n);
      for (int i = 0; i < n; i++)
        for (int j = 0; j < trials; j++)
          b.a[j][i] = a.a[i][j];
      auto chosen = b.rank();
      assert(int(chosen.size()) <= dim);
      vector<Column> keep;
      for (int i : chosen)
        keep.push_back(std::move(cols[i]));
      cols.swap(keep);
      int u = cols.size();
      long long terms = 0;
      for (auto &c : cols)
        terms += c.size();
      cerr << "basis " << *this << " " << n << " -> " << u << "/" << dim
           << " terms " << terms << " " << timer() << endl;
      aim = u + max({100, (dim - u) * 3, dim / 8});
      if (prev == u)
        aim += dim / 4;
      prev = u;
    }
  }
};

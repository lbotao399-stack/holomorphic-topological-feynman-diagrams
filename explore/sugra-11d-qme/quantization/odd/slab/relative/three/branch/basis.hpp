#include "core.hpp"
// 3 generates F17*. Use 255 for zero and saturated addition.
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
struct Term {
  uint32_t id[4];
};
struct Bundle {
  uint16_t pos[4]{};
  Byte len = 0, scale = 0;
};
using Column = vector<Term>;
struct Minor {
  int msk, order, slot[5], cut[5];
};
// Index the 56 possible triples at eight slots in colexicographic order.
int triple(int mask) {
  assert(__builtin_popcount(mask) == 3);
  int i = __builtin_ctz(mask);
  mask &= mask - 1;
  int j = __builtin_ctz(mask);
  mask &= mask - 1;
  int k = __builtin_ctz(mask);
  return i + j * (j - 1) / 2 + k * (k - 1) * (k - 2) / 6;
}
struct Basis : Shape {
  vector<Column> cols;
  vector<Bundle> bundles;
  unordered_map<uint64_t, uint32_t> ids;
  vector<Lane> packed;
  int g[W]{};
  uint32_t pack(uint16_t *src, int len, int offset = 0) {
    assert(len >= 1 && len <= 4);
    uint64_t key = len * 16 + offset;
    for (int i = 0; i < len; i++)
      key = (key << 12) | src[i];
    auto [it, fresh] = ids.try_emplace(key, bundles.size());
    if (fresh) {
      assert(bundles.size() < 10000000);
      Bundle t;
      t.len = len;
      t.scale = offset;
      copy(src, src + len, t.pos);
      bundles.push_back(t);
    }
    return it->second;
  }
  void prepare() {
    packed.resize(bundles.size());
    for (int i = 0; i < (int)bundles.size(); i++) {
      auto &t = bundles[i];
#if defined(__aarch64__) && !defined(SCALAR)
      for (int l = 0; l < W; l += 16) {
        auto v = vdupq_n_u8(t.scale);
        for (int j = 0; j < t.len; j++)
          v = vqaddq_u8(v, vld1q_u8(tab[t.pos[j]].v + l));
        vst1q_u8(packed[i].v + l, v);
      }
#else
      for (int l = 0; l < W; l++) {
        int s = t.scale;
        for (int j = 0; j < t.len; j++)
          s += tab[t.pos[j]].v[l];
        packed[i].v[l] = min(255, s);
      }
#endif
    }
  }
  vector<Minor> minors;
  vector<Lane> tab;
  vector<WedgePattern> forms;
  vector<vector<Perm>> actions;
  vector<Descriptor> desc;
  set<uint64_t> marked;
  Basis(const Shape &s) : Shape(s), forms(patterns(s)) {
    assert(h() <= 8 && !forms.empty());
    tab.resize(1 << h());
    for (int m = 1; m < (1 << h()); m++) {
      int d = __builtin_popcount(m);
      if (d > 5)
        continue;
      Minor v{};
      v.msk = m;
      v.order = d;
      for (int i = 0, t = m; t; t &= t - 1, i++) {
        v.slot[i] = __builtin_ctz(t);
        v.cut[i] = m ^ (1 << v.slot[i]);
      }
      minors.push_back(v);
    }
    for (auto &t : forms)
      actions.push_back(t.perms(*this, s));
  }
  void load(const Waves &w, int lane) {
    g[lane] = 1;
    int value[256];
    value[0] = 1;
    for (auto &v : minors) {
      int sum = 0;
      for (int j = 0; j < v.order; j++)
        sum +=
            sign(v.order + j + 1) * value[v.cut[j]] * w[v.slot[j]][v.order - 1];
      value[v.msk] = md(sum);
      tab[v.msk].v[lane] = logs.L[value[v.msk]];
    }
  }
  Column expand(const Descriptor &d, const vector<Perm> &moves,
                uint64_t *hash = nullptr, int active = -1, bool mixed = false) {
    if (moves.empty())
      return {};
    const WedgePattern &t = forms[d.pat];
    vector<pair<Move, int>> terms;
    terms.reserve(moves.size());
    for (auto &v : moves) {
      int sg = v.sg, at = 0;
      Move term{};
      for (int mask : d.masks)
        if (mask) {
          int next = 0;
          for (int b = mask; b; b &= b - 1) {
            int k = v.momentum[__builtin_ctz(b)];
            sg *= sign(__builtin_popcount(next >> (k + 1)));
            next |= 1 << k;
          }
          if (mixed && at >= 3) {
            // Each triple needs its own selected transverse vector.
            int t = v.role[n() + at - 3] - n();
            assert(t >= 0 && t < p && !q);
            next |= (3 + t) << h();
          }
          term.masks[at++] = next;
        }
      auto pair = [&](int i, int j) {
        assert(i != j);
        if (i > j)
          sg = -sg;
        term.masks[at++] = (1 << i) | (1 << j);
      };
      for (auto [i, j] : t.pairs) {
        int a = v.role[i], b = v.role[j];
        if (active >= 0 && ((active >> a & 1) || (active >> b & 1))) {
          // Use the horizontal determinant when the unchosen active vector
          // occupies one of the two horizontal slots of a wedge.
          if (active >> b & 1) {
            swap(a, b);
            sg = -sg;
          }
          assert((active >> a & 1) && !(active >> b & 1));
          if (mixed) {
            assert(p == 2 && !q);
            // Two transverse components in the same triple are possible.
            // Their contribution and the horizontal pair form one factor.
            int product = -1;
            for (int j = 0; j < 2; j++)
              for (int k : t.groups[j])
                if (v.role[k] == a)
                  product = j;
            assert(product >= 0);
            int code = term.masks[3 + product];
            int index = (code >> h()) - 3;
            assert(index >= 0 && index < 2);
            term.masks[3 + product] = (6 << h()) + ((8 * index + b) << 6) +
                                      triple(code & ((1 << h()) - 1));
            term.masks[at++] = 0;
          } else
            term.masks[at++] = (2 << h()) | (a << 3) | b;
        } else
          pair(a, b);
      }
      for (int i : t.free) {
        int label = v.momentum[d.pairs[i]];
        if (active >= 0 && (active >> v.role[i] & 1))
          term.masks[at++] = (1 << h()) | ((v.role[i] << 3) + label);
        else
          pair(v.role[i], label);
      }
      assert(at == n() + 4);
      sort(term.masks.begin(), term.masks.begin() + at);
      terms.push_back({term, sg});
    }
    sort(terms.begin(), terms.end());
    Column out;
    uint64_t id = 0;
    for (int i = 0; i < int(terms.size());) {
      int j = i, sg = 0;
      while (j < int(terms.size()) && terms[j].first == terms[i].first)
        sg += terms[j++].second;
      auto *raw = terms[i].first.masks.data();
      i = j;
      int c = md(sg);
      if (!c)
        continue;
      for (int k = 0; k < n() + 4; k++)
        id = id * 1000003 + raw[k];
      id = id * 1000003 + c;
      Term t{};
      for (int k = 0; k < 4; k++) {
        int a = (n() + 4) * k / 4, b = (n() + 4) * (k + 1) / 4;
        t.id[k] = pack(raw + a, b - a, k ? 0 : logs.L[c]);
      }
      out.push_back(t);
    }
    if (hash)
      *hash = id;
    return out;
  }
  bool generate() {
    Descriptor d{};
    d.pat = gen() % forms.size();
    auto &f = forms[d.pat];
    array<int, 16> need{}, size{};
    int nd = 0;
    for (int i = 0; i < 1 + r; i++)
      size[nd++] = 5;
    for (int i = 0; i < 2 + q - r; i++)
      size[nd++] = 4;
    for (int i = 0; i < p - q; i++)
      size[nd++] = 3;
    if (!p)
      size[nd++] = 2;
    assert(nd <= 6);
    for (int i : f.free)
      size[nd + i] = 1;
    for (int i = 0; i < h(); i++)
      need[i] = x[i] + 1;
    Row seq(h());
    iota(seq.begin(), seq.end(), 0);
    for (int i = h() - 1; i > 0; i--)
      swap(seq[i], seq[gen() % (i + 1)]);
    if (gen() % 4)
      stable_sort(seq.begin(), seq.end(),
                  [&](int i, int j) { return need[i] > need[j]; });
    int bias = gen() % 3 ? 1 : 4;
    for (int i : seq)
      while (need[i]) {
        int opt[64], count = 0;
        for (int j = 0; j < nd + h(); j++) {
          if (!size[j] || (j < nd ? (d.masks[j] >> i & 1) : (j == nd + i)))
            continue;
          for (int t = 0; t < (j < nd ? size[j] : bias); t++)
            opt[count++] = j;
        }
        if (!count)
          return false;
        int j = opt[gen() % count];
        if (j < nd)
          d.masks[j] |= 1 << i;
        else
          d.pairs[j - nd] = i;
        size[j]--;
        need[i]--;
      }
    uint64_t id;
    auto t = expand(d, actions[d.pat], &id);
    if (t.empty() || !marked.insert(id).second)
      return false;
    cols.push_back(std::move(t));
    desc.push_back(d);
    return true;
  }
  template <int H>
  void eval(int scale, const int *mult, Matrix &res, int offset, int begin,
            int count) {
    assert(h() == H);
    prepare();
    for (auto const &c : cols) {
      if (c.empty()) {
        offset++;
        continue;
      }
      alignas(16) unsigned short sums[W]{};
      for (size_t u = 0; u < c.size(); u += 4095) {
        size_t e = min(c.size(), u + 4095);
        unsigned short temp[W]{};

#if defined(__aarch64__) && !defined(SCALAR)
        auto lut = vld1q_u8(logs.E);
        uint16x8_t acc[W / 8]{};
        for (size_t z = u; z < e; z++) {
          auto const &t = c[z];
          for (int j = 0; j < W / 16; j++) {
            auto a = vqaddq_u8(vld1q_u8(packed[t.id[0]].v + j * 16),
                               vld1q_u8(packed[t.id[1]].v + j * 16));
            auto b = vqaddq_u8(vld1q_u8(packed[t.id[2]].v + j * 16),
                               vld1q_u8(packed[t.id[3]].v + j * 16));
            auto sum = vqaddq_u8(a, b);
            auto ite = vorrq_u8(vandq_u8(sum, vdupq_n_u8(15)),
                                vceqq_u8(sum, vdupq_n_u8(255)));
            auto values = vqtbl1q_u8(lut, ite);
            acc[2 * j] = vaddw_u8(acc[2 * j], vget_low_u8(values));
            acc[2 * j + 1] = vaddw_high_u8(acc[2 * j + 1], values);
          }
        }
        for (int k = 0; k < W / 8; k++)
          vst1q_u16(temp + 8 * k, acc[k]);
#else
        for (size_t z = u; z < e; z++)
          for (int j = 0; j < count; j++) {
            auto const &t = c[z];
            int s = 0;
            bool zero = false;
            for (auto id : t.id) {
              int v = packed[id].v[j];
              if (v == 255) {
                zero = true;
                break;
              }
              s += v;
            }
            if (!zero)
              temp[j] += logs.E[s % 16];
          }
#endif
        for (int j = 0; j < count; j++)
          sums[j] = md(sums[j] + temp[j]);
      }
      for (int j = 0; j < count; j++) {
        auto &v = res.a[offset][begin + j];
        v = md(v + scale * mult[j] * g[j] * sums[j]);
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
      CASE(0)
      CASE(1)
      CASE(2)
      CASE(3) CASE(4) CASE(5) CASE(6) CASE(7) CASE(8) CASE(9) default : abort();
    }
#undef CASE
  }
#include "select.hpp"
};

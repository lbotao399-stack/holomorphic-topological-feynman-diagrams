// Rank tests using the sl9 chart in the exceptional colour comparison.
#include "traces.h"

namespace twenty {
constexpr int a0 = 5;
Mat sample(int i, int k) {
  Mat A{};
  Rnd rnd(1000000ULL * i + 10000 * k + 156378);
  int sum = 0;
  for (int j = 0; j < 8; j++) {
    A[j][j] = rnd.rand();
    sum += A[j][j];
  }
  A[8][8] = mod(-sum);
  if (k >= 2)
    for (int j = 0; j < a0; j++)
      for (int h = 0; h < a0; h++)
        if (j != h)
          A[j][h] = rnd.rand();
  return A;
}
// A block is determined by the inactive coordinate labels.
struct Block {
  vector<int> v;
  vector<array<int, 4>> mark;
};
template <int N> vector<Block> blocks(int a) {
  map<vector<int>, int> idx;
  vector<Block> out;
  int id[N], j[N];
  auto add = [&](int i, vector<int> tag) {
    auto [it, ok] = idx.emplace(tag, idx.size());
    if (ok)
      out.emplace_back();
    int h = id[i] = it->second;
    j[i] = out[h].v.size();
    out[h].v.push_back(i);
  };
  if (N == 81) {
    for (int x = 0; x < 9; x++)
      for (int y = 0; y < 9; y++)
        add(9 * x + y, {x < a ? -1 : x, y < a ? -1 : y});
  } else {
    int m = 0;
    for (int x = 0; x < 9; x++)
      for (int y = x + 1; y < 9; y++)
        for (int z = y + 1; z < 9; z++)
          add(m++, {x < a ? -1 : x, y < a ? -1 : y, z < a ? -1 : z});
  }
  for (int k = 0; k < 81; k++) {
    if (k % 10 && (k / 9 >= a || k % 9 >= a))
      continue;
    Mat m{};
    m[k / 9][k % 9] = 1;
    Sparse<N> op;
    op.make(m);
    auto append = [&](int x, int y, int v) {
      assert(id[x] == id[y]);
      out[id[x]].mark.push_back({k, j[x], j[y], v});
    };
    for (int i = 0; i < N; i++)
      if (op.diag[i])
        append(i, i, op.diag[i]);
    for (auto [i, l, v] : op.off)
      append(i, l, v);
  }
  return out;
}
template <int N, int n>
void oneblock(const EvalPlan &ep, const Block &b,
              const vector<array<array<int, N>, N>> &input, vector<int> &ans,
              vector<Grad> &g) {
  using Dense = array<array<uint16_t, n>, n>;
  vector<Dense> op(ep.nlab + 1);
  for (int t = 1; t <= ep.nlab; t++)
    for (int i = 0; i < n; i++)
      for (int j = 0; j < n; j++)
        op[t][i][j] = input[t][b.v[j]][b.v[i]];
  // Store each prefix transposed, including both directions of a trace.
  vector<Dense> T(ep.halves.size());
  for (int i = 0; i < n; i++)
    T[0][i][i] = 1;
  for (int k = 1; k < ep.halves.size(); k++) {
    auto [a, u] = ep.halves[k];
    const auto &A = op[u];
    const auto &B = T[a];
    auto &W = T[k];
    if (u == 1) {
      for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++)
          W[i][j] = A[i][i] * B[i][j] % prime;
    } else {
      for (int i = 0; i < n; i++) {
        unsigned buf[n] = {};
        for (int l = 0; l < n; l++)
          for (int j = 0; j < n; j++)
            buf[j] += A[i][l] * B[l][j];
        for (int j = 0; j < n; j++)
          W[i][j] = buf[j] % prime;
      }
    }
  }
  for (int i = 0; i < g.size(); i++) {
    auto [a, c] = ep.gradidx[i];
    int sign = len(ep.grads[i]) % 2 ? 1 : -1;
    for (auto [h, j, l, v] : b.mark) {
      int x = T[a][j][l];
      if (N == 84)
        x += sign * T[c][j][l];
      g[i][h] += v * x;
    }
  }
  auto tr = [&](int a, int c) {
    unsigned v = 0;
    for (int i = 0; i < n; i++)
      for (int j = 0; j < n; j++)
        v += T[a][i][j] * T[c][j][i];
    return int(v % prime);
  };
  for (int i = 0; i < ep.indices.size(); i++) {
    auto [a, c, d, f] = ep.indices[i];
    int z = tr(a, c);
    if (N == 84)
      z += (len(ep.words[i]) % 2 ? -1 : 1) * tr(d, f);
    ans[i] += z;
  }
}
template <int N>
void active(const EvalPlan &ep, int row, int a, vector<int> &ans,
            vector<Grad> &g) {
  static map<int, vector<Block>> all;
  if (!all.count(a))
    all.emplace(a, blocks<N>(a));
  vector<array<array<int, N>, N>> input(ep.nlab + 1);
  for (int t = 1; t <= ep.nlab; t++) {
    Sparse<N> op;
    op.make(sample(row, t));
    for (int i = 0; i < N; i++)
      input[t][i][i] = op.diag[i];
    for (auto [j, k, z] : op.off)
      input[t][j][k] = mod(input[t][j][k] + z);
  }
  for (auto &b : all[a]) {
    switch (b.v.size()) {
    case 1:
      oneblock<N, 1>(ep, b, input, ans, g);
      break;
    case 5:
      oneblock<N, 5>(ep, b, input, ans, g);
      break;
    case 10:
      oneblock<N, 10>(ep, b, input, ans, g);
      break;
    case 25:
      oneblock<N, 25>(ep, b, input, ans, g);
      break;
    default:
      assert(false);
    }
  }
}
vector<int> fast(const EvalPlan &ep, int row, vector<Grad> &g) {
  vector<int> ans(ep.words.size());
  g.assign(ep.grads.size(), Grad{});
  int a = a0;
  active<81>(ep, row, a, ans, g);
  active<84>(ep, row, a, ans, g);
  for (auto &z : ans)
    z = mod(z);
  for (auto &m : g)
    for (auto &z : m)
      z = mod(z);
  return ans;
}

void read(Shape &sh, Col &c, const string &rec, EvalPlan &ep) {
  vector<int> lengths, perm;
  bool slash = false;
  for (char t : rec) {
    if (t == '/') {
      assert(!slash);
      slash = true;
      continue;
    }
    (slash ? perm : lengths).push_back(dig(t));
  }
  assert(perm.size() == sh.q &&
         accumulate(lengths.begin(), lengths.end(), 0) == sh.q &&
         lengths.size() <= 9);
  for (int k : lengths)
    assert(k >= 2);
  auto v = perm;
  sort(v.begin(), v.end());
  for (int i = 0; i < sh.q; i++)
    assert(v[i] == i);
  if (c.marked) {
    assert(lengths.size() >= 2 && 7 <= lengths[1] && lengths[1] <= lengths[0] &&
           lengths[0] <= 13);
    if (lengths[0] == 13) {
      // The fully symmetric degree-fourteen marked trace must drop out.
      bool repeated = false;
      for (int z = 0; z < sh.height.size(); z++) {
        int h = 0;
        for (int j = 0; j < 13; j++)
          if (sh.base[z] <= perm[j] && perm[j] < sh.base[z] + sh.height[z])
            h++;
        if (h >= 2)
          repeated = true;
      }
      assert(repeated);
    }
  }
  sh.walk(c, lengths, perm, 0, 1, ep);
  for (auto it = c.terms.begin(); it != c.terms.end();) {
    if (!it->second)
      it = c.terms.erase(it);
    else
      ++it;
  }
}

void check(string name, int raw, int marked) {
  Shape sh(name);
  assert((sh.q == 19 || sh.q == 20) && name.size() <= 6);
  EvalPlan ep;
  vector<Col> cols(raw + marked);
  for (int i = 0; i < cols.size(); i++) {
    string rec;
    assert(cin >> rec);
    cols[i].marked = i >= raw;
    read(sh, cols[i], rec, ep);
  }
  Rank rw(cols.size());
  ep.prepare();
  vector<Grad> g;
  for (int i = 0; i < cols.size() + 6 && rw.n < cols.size(); i++) {
    auto y = fast(ep, i, g);
    vector<int> row;
    for (auto &c : cols)
      row.push_back(evalcol(c, y, g));
    rw.add(std::move(row));
  }
  cout << name << " ordinary " << raw << " marked " << marked << " rank "
       << rw.n << "/" << cols.size() << endl;
  assert(rw.n == cols.size());
}
} // namespace twenty
int main() {
  string name;
  int raw, marked;
  while (cin >> name >> raw >> marked)
    twenty::check(name, raw, marked);
  assert(cin.eof());
}

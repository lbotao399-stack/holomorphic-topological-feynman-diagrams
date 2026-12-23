// Exact modular lower bounds for two consecutive scalar maps.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <tuple>
#include <utility>
#include <vector>
using namespace std;

constexpr int prime = 1009;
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
using Entry = pair<int, int>;
using Col = vector<Entry>;
using Mat = vector<Col>;
using Dense = vector<VI>;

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
  Mat const &columns;
  int direction, floor;
  int lower = 0;
  vector<Pivot> pivots;
  VI where;
  vector<Block> blocks;
  System(VI const &l, VI const &r, Mat const &c, int step, int cutoff)
      : level(l), line(r), columns(c), direction(step), floor(cutoff),
        where(l.size(), -1) {}
  // Eliminate equal commuting degrees first. The second map can omit
  // the middle rows already used by the first, since their product is zero.
  void factor(VI &used) {
    VI data(level.size());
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
          if (level[i] == degree && !used[i])
            n++;
        if (n)
          order.push_back({n, j});
      }
      sort(order.begin(), order.end());
      Block block{start, stop, {}};
      int base = pivots.size();
      for (auto [n, j] : order) {
        fill(data.begin() + start, data.begin() + stop, 0);
        for (auto [i, v] : columns[j])
          if (level[i] == degree && !used[i])
            data[i] = v;
        Col log;
        for (int i = start; i < stop; i++) {
          int coeff = data[i];
          if (!coeff)
            continue;
          if (where[i] < 0) {
            int factor = inverse(coeff);
            Pivot pv{i, j, factor, {}, std::move(log)};
            for (int k = i; k < stop; k++)
              if (data[k])
                pv.linear.push_back({k, mod(factor * data[k])});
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
          for (auto [k, v] : pivots[id].linear)
            data[k] = mod(data[k] - coeff * v);
        }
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
      start = stop;
    }
    for (auto const &pv : pivots)
      used[pv.row] = 1;
    if (direction > 0)
      reverse(blocks.begin(), blocks.end());
  }

  // Start with the unused middle coordinates. Solve on chosen columns
  // through all retained degrees, then rank the responses on other columns.
  int transfer(VI const &free) {
    if (free.empty())
      return 0;
    int width = free.size();
    using Tiny = vector<int16_t>;
    vector<Tiny> values(level.size());
    auto relevant = [&](int l) {
      return l >= floor && (direction > 0 ? l <= level[free.back()]
                                          : l >= level[free.front()]);
    };
    for (int i = 0; i < int(level.size()); i++)
      if (relevant(level[i]))
        values[i].resize(width);
    for (int i = 0; i < width; i++)
      values[free[i]][i] = 1;
    vector<Tiny> rhs(pivots.size());
    vector<int64_t> accum(width);
    auto add = [&](int factor, Tiny const &source) {
      if (source.empty())
        return;
      for (int k = 0; k < width; k++)
        accum[k] += factor * source[k];
    };
    for (auto const &block : blocks) {
      if (!relevant(level[block.start]))
        continue;
      for (int id : block.items) {
        auto const &pv = pivots[id];
        auto &row = rhs[id];
        row.resize(width);
        fill(accum.begin(), accum.end(), 0);
        for (auto [i, v] : columns[pv.col])
          add(v, values[i]);
        for (auto [i, v] : pv.elimination)
          add(-v, rhs[i]);
        for (int k = 0; k < width; k++)
          row[k] = mod(accum[k] * pv.multiplier);
      }
      for (int i = block.stop - 1; i >= block.start; i--) {
        int id = where[i];
        if (id < 0)
          continue;
        auto const &pv = pivots[id];
        auto &row = values[i];
        for (int k = 0; k < width; k++)
          accum[k] = -rhs[id][k];
        for (auto [r, v] : pv.linear)
          if (r != i && where[r] >= 0)
            add(-v, values[r]);
        for (int k = 0; k < width; k++)
          row[k] = mod(accum[k]);
      }
      for (int id : block.items)
        Tiny{}.swap(rhs[id]);
    }
    Dense constraints(width);
    VI chosen(columns.size());
    for (auto const &pv : pivots)
      chosen[pv.col] = 1;
    int rank = 0;
    for (int j = 0; j < int(columns.size()); j++) {
      if (!relevant(line[j]))
        continue;
      VI row(width);
      fill(accum.begin(), accum.end(), 0);
      for (auto [i, v] : columns[j])
        add(v, values[i]);
      for (int k = 0; k < width; k++)
        row[k] = mod(accum[k]);
      for (int k = 0; k < width; k++) {
        int distance = direction * (level[free[k]] - line[j]);
        if (chosen[j])
          require(!row[k]);
        if (distance <= 0)
          require(!row[k]);
      }
      for (int k = 0; k < width; k++)
        if (row[k]) {
          if (constraints[k].empty()) {
            int iv = inverse(row[k]);
            for (int &x : row)
              x = mod(iv * x);
            constraints[k] = std::move(row);
            rank++;
            break;
          }
          int x = row[k];
          for (int t = k; t < width; t++)
            row[t] = mod(row[t] - x * constraints[k][t]);
        }
    }
    return rank;
  }
};

int main() {
  ios::sync_with_stdio(false);
  cin.tie(nullptr);
  require(getint() == prime);
  int T = getint(), n = getint(), limit = getint();
  int floor = getint();
  array<VI, 3> degrees;
  for (auto &v : degrees)
    v.resize(getint());
  for (auto &v : degrees) {
    for (int &x : v)
      x = getint();
    require(is_sorted(v.begin(), v.end()));
  }
  array<Mat, 2> maps;
  for (int side = 0; side < 2; side++) {
    maps[side].resize(degrees[side].size());
    int j = -1;
    for (auto &col : maps[side]) {
      j++;
      int size = getint();
      col.reserve(size);
      while (size--) {
        int i = getint(), v = getint();
        require(i >= 0 && i < int(degrees[side + 1].size()) && v > 0 &&
                v < prime);
        int step = degrees[side + 1][i] - degrees[side][j];
        require(0 <= step && step <= limit);
        if (degrees[side][j] < floor)
          require(step == 0);
        col.push_back({i, v});
      }
    }
  }
  require(cin.peek() == EOF);
  Mat transposed(degrees[2].size());
  for (int i = 0; i < int(maps[1].size()); i++)
    for (auto [j, v] : maps[1][i])
      transposed[j].push_back({i, v});
  VI check(degrees[2].size());
  VI touched;
  for (int i = 0; i < int(maps[0].size()); i++) {
    touched.clear();
    for (auto [j, u] : maps[0][i])
      for (auto [k, v] : maps[1][j]) {
        require(degrees[2][k] - degrees[0][i] <= limit);
        if (!check[k])
          touched.push_back(k);
        check[k] = mod(check[k] + u * v);
      }
    for (int k : touched)
      require(!check[k]);
  }
  maps[1] = {};
  VI used(degrees[1].size());
  System incoming(degrees[1], degrees[0], maps[0], 1, floor);
  System outgoing(degrees[1], degrees[2], transposed, -1, floor);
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
  int a = incoming.transfer(free), b = outgoing.transfer(free);
  require(a + b <= int(free.size()));
  cout << " " << a << " " << b << " " << int(free.size()) - a - b << "\n";
}

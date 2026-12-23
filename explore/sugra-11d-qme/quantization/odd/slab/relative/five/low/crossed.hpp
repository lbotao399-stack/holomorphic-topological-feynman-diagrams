void singleton(Waves &w, const Shape &s, int d) {
  assert(s.r == 2 && 0 <= d && d < s.l());
  for (int i = 0; i < s.h(); i++) {
    w[i].p[4] = (i == d);
    if (i >= s.l())
      w[i].u = {0, 0, 0, 0, 1};
    assert(!dot(w[i].p, w[i].u));
  }
}
struct Restricted {
  map<pair<int, int>, vector<Column>> cache;
  void enter(Basis &b, int active, int source) {
    assert(b.r == 1 && b.h() == 8 && b.l() == 7 && 0 <= active && active < 7 &&
           0 <= source && source < 8);
    auto [it, fresh] = cache.try_emplace({active, source});
    auto &sub = it->second;
    if (fresh) {
      sub.resize(b.cols.size());
      int target = active * b.m() + source;
      for (int pos = 0; pos < int(b.cols.size()); pos++) {
        for (auto &t : b.cols[pos]) {
          int half = (active >= 3);
          auto &pack = b.bundles[t.id[2 + half]];
          assert(pack.len == 3 + half);
          if (pack.pos[active - 3 * half] == target)
            sub[pos].push_back(t);
        }
      }
    }
    b.cols.swap(sub);
  }
  void leave(Basis &b, int active, int source) {
    b.cols.swap(cache.at({active, source}));
  }
};
using Families = map<pair<int, int>, vector<Action>>;
Families restrict_plan(const Shape &s, const vector<Action> &items, int d) {
  assert(s.r == 2);
  Families out;
  for (auto &p : items) {
    if (p.i >= s.l())
      continue;
    int mark = p.order.back();
    assert(mark >= s.l());
    int other = 2 * s.l() + 1 - mark;
    int active = find(p.order.begin(), p.order.end(), other) - p.order.begin();
    int source =
        (d == p.i || d == p.j)
            ? p.pos
            : find(p.order.begin(), p.order.end(), d) - p.order.begin();
    assert(active >= 0 && active < s.l() && source >= 0 && source < s.h() - 1);
    if (active == source)
      assert(p.i == d && p.j == other);
    out[{active, source}].push_back(p);
  }
  return out;
}

Plans crossed(const Shape &g) {
  assert(g.r == 2);
  Plans result;
  for (int i = 0; i < g.h(); i++)
    for (int j = i + 1; j < g.h(); j++) {
      for (int mark = g.l(); mark < g.h(); mark++)
        if (mark != i) {
          Row order{j};
          for (int u = 0; u < g.h(); u++)
            if (u != i && u != j)
              order.push_back(u);
          int sg = sign(i + j);
          auto key = [&](int u) {
            return pair(u == mark, g.x[u] + (u == j ? g.x[i] : 0));
          };
          for (int x = 1; x < int(order.size()); x++)
            for (int t = x; t && key(order[t]) < key(order[t - 1]); t--) {
              swap(order[t], order[t - 1]);
              sg = -sg;
            }
          Shape src{g.d, {}, 1};
          for (int u : order)
            src.x.push_back(key(u).second);
          int pos = find(order.begin(), order.end(), j) - order.begin();
          int count = 1;
          while (count <= 1 + max(g.x[i], g.x[j]))
            count *= 2;
          assert(count <= 16);
          for (int t = 0; t < count; t++) {
            int z = powp(3, t * 16 / count);
            result[src].push_back(
                {i, j, md(sg * inv(count) * powp(inv(z), g.x[i] + 1)), z, pos,
                 order});
          }
        }
    }
  return result;
}

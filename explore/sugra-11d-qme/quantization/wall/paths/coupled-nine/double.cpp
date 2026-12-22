// One vector row and the completing row, with all other slots graded.
#ifndef K
#define K 2
#endif
#define TYPE 1
#define SINGLE_ACTIVE_DOUBLE
#include "../pure-nine/frame.hpp"
struct Test {
  int g;
  vector<pair<Quads, int>> terms;
};
pair<int, int> shear_rank[3];
// A degree-one shear cochain has four components and one extra unit of
// fifth charge. Check that its differential fills the required rank.
void verify_lift() {
  auto original = d;
  d++;
  bases();
  for (int mode : {1, 2}) {
    Table A(mode);
    Sparse eq(4 * A.vars, 4 * A.vars);
    for (int g = min_charge + 1; g < 2 * K; g++)
      for (auto &f : sub[g])
        for (auto &u : A.labels[g + 1])
          for (int i = 0; i < 4; i++)
            for (int j = i + 1; j < 4; j++) {
              Row r;
              expand(A.make(f, u), A.nq, mode == 2, 0, 1,
                     [&](const auto &t, int z) {
                       action(t, A.nq, mode == 2, 4, i, z,
                              [&](const auto &h, int w) {
                                A.put(r, h, w, j * A.vars);
                              });
                       action(t, A.nq, mode == 2, 4, j, -z,
                              [&](const auto &h, int w) {
                                A.put(r, h, w, i * A.vars);
                              });
                     });
              eq.add(r);
            }
    cout << " shear1-" << mode << " " << eq.rank;
    // The rank in degree zero is checked after restoring d.
    shear_rank[mode] = {4 * A.vars, eq.rank};
  }
  d = original;
  aux.clear();
  for (int j = 0; j <= max_ch; j++) {
    frames[j].clear();
    sub[j].clear();
  }
}
int main(int argc, char **argv) {
  assert(argc == 3);
  d = atoi(argv[1]);
  sym = atoi(argv[2]);
  assert(2 <= d && d <= 2 * K && sym >= 0 && d + sym <= 12);
  if constexpr (K == 3)
    assert(2 * d + sym >= 6);
  cout << "prime " << P << " d " << d << " p " << sym;
  init();
  choose();
  if constexpr (K == 3)
    verify_lift();
  bases();
  Table H(0), F(1), G(2);
  if constexpr (K == 3)
    for (const Table *a : {&F, &G}) {
      auto [n1, r] = shear_rank[a->mode];
      assert(n1 == r + expected(*a));
    }
  Sparse el(H.vars, H.vars);
  prep(H, F, G, el);
  int xi = 0;
  for (const auto &t : H.reps) {
    int m = d + sym - t.a[0];
    for (int j = 0; j < K; j++) {
      auto q = t.q[j];
      m += (q[0] == 3) - (q[1] == 3) - (q[2] == 3);
    }
    if (m < 3)
      el.add({{xi, 1}});
    xi++;
  }
  int m, g;
  vector<Test> tests;
  while (cin >> m >> g) {
    assert(m >= 1 && m <= 24 && g >= 2 && g <= 2 * K + 2);
    Test r{g, vector<pair<Quads, int>>(m)};
    for (auto &[qs, z] : r.terms) {
      cin >> z;
      assert(abs(z) <= 100);
      for (auto &q : qs) {
        int i;
        cin >> i;
        assert(cin && i >= 0 && i < 70);
        q = qb[i];
      }
    }
    tests.push_back(r);
  }
  stable_sort(tests.begin(), tests.end(),
              [](auto &a, auto &b) { return a.terms.size() < b.terms.size(); });
  assert(!tests.empty());

  for (auto &x : tests) {
    if (el.rank == el.n)
      break;
    for (auto &f : sub[x.g]) {
      Row r;
      for (auto &[qs, k] : x.terms) {
        Data t{};
        static_cast<Frame &>(t) = f;
        t.q = qs;
        build(H, t, k, r);
      }
      if (r.empty())
        continue;
      el.add(r);
    }
  }
  cout << " full rank " << el.rank << " of " << el.n << endl;
  assert(el.rank == el.n);
}

// Symmetric square of the octics.  Only the exceptional (9,7,1,1)
// test needs the pair of sixes with a symmetric fourth power.
#define CYCLIC19_LIBRARY
#include "cyclic19/cyclic.cpp"

void sixes(const M &source, Table &pair) {
  M split;
  for (auto &term : source)
    if (mod(term.second)) {
      auto &q = term.first;
      int m = mod(term.second);
      for (auto &row : q)
        m = mod(m * choose(count(row.begin(), row.begin() + 8, 1), 2));
      if (!m)
        continue;
      // The two removed slots in each row are the first two, since the
      // inputs are sorted. The multiplicity above restores all choices.
      for (int i = 0; i < 64; i++)
        if (__builtin_popcount(i) == 3)
          for (int j = 0; j < 64; j++)
            if (__builtin_popcount(j) == 3) {
              int used[2] = {};
              Position pos{};
              for (int r = 0; r < 2; r++)
                for (int k = 0; k < 6; k++) {
                  int h = ((r ? j : i) >> k) & 1;
                  pos[h][used[h]++] = q[r][k + 2];
                }
              for (auto &row : pos)
                sort(row.begin(), row.begin() + 6);
              auto &x = split[pos];
              x = mod(x + m);
            }
    }
  pair.build(split);
}
int main() {
  string name;
  int m, t;
  while (cin >> m >> name >> t) {
    Young y(name);
    assert(m == 16 && y.lab.size() == 18 && t > 0 && t <= 6);
    Table left, right, pair;
    left.signature = 88;
    right.signature = 106;
    // The 104 branch just multiplies two prescribed cyclic blocks.
    pair.signature = 104;
    for (int i = 0; i < t; i++) {
      Plan z(18, m);
      M v;
      y.build(z, v);
      left.build(v);
      right.build(v);
      if (name == "9711")
        sixes(v, pair);
    }
    Rank r(t);
    cout << "D " << name << " " << t;
    for (auto *table : {&left, &right, &pair}) {
      if (table == &pair && name != "9711")
        break;
      for (int j = 0; j < t + 3; j++)
        r.push(table->eval(j));
      cout << " " << (table == &pair ? 664 : table->signature) << " " << r.rank;
    }
    cout << endl;
    assert(r.rank == t);
  }
  assert(cin.eof());
}

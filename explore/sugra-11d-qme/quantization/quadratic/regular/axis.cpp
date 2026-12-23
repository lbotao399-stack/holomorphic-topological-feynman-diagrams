// Add one outgoing row to the joint second-order supported quotient.
#define REGULAR_LIBRARY
#include "regular.cpp"
int main() {
  for (int k = 1; k < 96; k++)
    invs[k] = inv(k);
  radial_height = 3;
  variation_count = 1;
  Transfer tc({11, 6, -3, -20, 30, 1, 40, 0, true}, -1);
  tc.factor();
  tc.generate(1);
  map<Word, int> labels;
  for (int i = 0; i < tc.N[1]; i++)
    if (tc.cells[tc.levels[1][i]].radial == 1)
      ck(labels.emplace(tc.basis[1][i], i).second);
  Pack row;
  int c, p, i, j, n;
  while (cin >> c >> p >> i >> j >> n) {
    Word w{Id(p), code(A, 0, 1), code(A, 0, 2), code(D, 0, i), code(D, 0, j)};
    for (int k = 0; k < n; k++) {
      int a;
      ck(cin >> a);
      w.push_back(code(Y, 0, a));
    }
    ck(labels.count(w));
    row.emplace_back(labels.at(w), c);
  }
  ck(cin.eof() && row.size() == 85);
  cout << "Additional outgoing row " << row.size() << endl;
  labels.clear();
  for (auto &x : tc.basis)
    Basis{}.swap(x);
  // This final equation is later than every original filtration block.
  tc.all[1].push_back(std::move(row));
  tc.chosen[1].push_back(0);
  tc.levels[2].push_back(tc.cells.size());
  tc.N[2]++;
  int rank = tc.rc[1] + tc.gain(1, 192);
  cout << "Augmented outgoing lower bound " << rank << endl;
  cout << "Middle minus incoming minus augmented outgoing "
       << tc.N[1] - 159472 - rank << endl;
  ck(tc.N[1] == 425452 && rank == 265980);
}

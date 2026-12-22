// Extract the labelled Cartan coefficients actually used in the rank
// computation.
#include "spin.hpp"

#include "octics.hpp"

#include "eighteen.hpp"

#include "fourteen.hpp"
void show(const string &name, vector<int> r, vector<int> y, vector<int> z,
          int x) {
  if (!mod(x))
    return;
  cout << name << ' ' << mod(x);
  for (int j = 0; j < r.size() && r[j]; ++j)
    cout << ' ' << r[j] - y[j] - z[j] << ',' << y[j] << ',' << z[j];
  cout << '\n';
}
int main(int argc, char **argv) {
  assert(argc == 3);
  init();
  load(argv[1]);
  load14(argv[2]);
  for (auto &[s, a] : rules) {
    vector<int> r;
    for (int i = s; i; i /= 32)
      r.push_back(i % 32);
    reverse(r.begin(), r.end());
    for (int j = 0; j < 5; j++)
      for (auto &[v, c] : a[j]) {
        vector<int> y, z;
        for (int i : v) {
          y.push_back(i / 19);
          z.push_back(i % 19);
        }
        show(groups[j], r, y, z, c);
      }
  }
  for (auto &[r, a] : formulas)
    for (auto &[y, c] : a)
      show(accumulate(y.begin(), y.end(), 0) ? "a4" : "e", {r.begin(), r.end()},
           {y.begin(), y.end()}, vector<int>(3), c);
  for (auto &[s, a] : T)
    for (auto &[v, c] : a) {
      vector<int> y, z;
      for (int i : v) {
        y.push_back(i % 9);
        z.push_back(i / 9);
      }
      show("844", {s / 100, s / 10 % 10, 4}, y, z, c);
    }
  map<int, vector<int>> lengths{
      {16, {16}},       {88, {8, 8}},     {106, {10, 6}},      {124, {12, 4}},
      {844, {8, 4, 4}}, {664, {6, 6, 4}}, {4444, {4, 4, 4, 4}}};
  for (auto &[s, a] : D)
    for (auto &[v, c] : a)
      show("88", lengths.at(s), {v.begin(), v.end()}, vector<int>(4), c);
}

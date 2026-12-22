#include "five.hpp"
using namespace five;
int main() {
  cout << "Prime " << P << endl;
  start();
  prepare();
  int mode = -1, p;
  W w;
  int blocks = 0, hcount = 0, fcount = 0;
  while (cin >> p) {
    if (mode != p) {
      mode = p;
      pot = p;
      labels();
    }
    for (auto &x : w)
      cin >> x;
    int h, hk, f, fk;
    cin >> h >> hk >> f >> fk;
    fcount += test(w, bands[4][w], 4, f, fk);
    hcount += test(w, bands[5][w], 5, h, hk - fk);
    blocks++;
  }
  assert(blocks == 580 && hcount == 2415 && fcount == 534);
  cout << "blocks " << blocks << " H " << hcount << " F " << fcount << endl;
}

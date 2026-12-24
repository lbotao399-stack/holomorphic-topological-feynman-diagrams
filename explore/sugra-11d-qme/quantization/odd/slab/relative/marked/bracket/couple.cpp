#include "archive.hpp"
int main(int argc, char **argv) {
  assert(argc == 3);
  int h = atoi(argv[1]), top = atoi(argv[2]);
  assert((h == MID - 1 || h == MID) && top >= 1 && top <= 2);
  Stream zero(h, 0, 128, 320), one(h, 10, 720, 450), two(h, 20, 520, 420);
  Stream *last = nullptr;
  for (auto *t : {&zero, &one, &two}) {
    if (t->sector > 10 * top)
      break;
    if (h == MID)
      t->read("incoming.log");
    t->margin = 42;
    t->limitrow = 12200;
    if (last) {
      t->attach(*last);
      gen.seed(764417 + 100 * t->sector);
    }
    t->run();
    if (t->K.rows())
      output(*t);
    else
      break;
    last = t;
  }
}

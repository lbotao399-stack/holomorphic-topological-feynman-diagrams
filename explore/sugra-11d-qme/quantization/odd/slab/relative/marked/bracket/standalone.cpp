#include "archive.hpp"

int main(int argc, char **argv) {
  assert(argc == 2);
  int sec = atoi(argv[1]);
  assert(MID == 9 && (sec == 20 || sec == 11));
  Stream t(MID, sec, 520, 440);
  t.read("incoming.log");
  t.limitrow = 10500;
  t.margin = 96;
  gen.seed(764417 + 100 * sec);
  t.run();
  assert(t.K.rows());
  output(t);
}

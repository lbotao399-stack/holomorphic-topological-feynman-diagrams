#include "archive.hpp"
int main() {
  Stream t(9, 10, 720, 450);
  t.read("incoming.log");
  t.margin = 80;
  t.limitrow = 12200;
  gen.seed(765417);
  t.run();
  output(t);
}

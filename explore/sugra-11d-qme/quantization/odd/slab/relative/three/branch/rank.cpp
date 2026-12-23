#ifdef INCOMING
#include "incoming.hpp"
#else
#include "outgoing.hpp"
#endif
int main(int argc, char **argv) {
  assert(argc == 2);
  int s = atoi(argv[1]);
  assert(s >= 200 && s <= 222);
#ifdef INCOMING
  assert(s != 222);
  Stream test(7, s, 4500, 400);
#else
  Stream test(8, s, 0, 460);
  if (s != 222)
    test.read("u" + to_string(s) + ".log");
  test.limitrow = 8600;
#endif
  test.run();
}

#ifdef INCOMING
#include "incoming.hpp"
#else
#include "outgoing.hpp"
#endif
int main(int argc, char **argv) {
  int s = atoi(argv[1]);
  int cap = argc > 2 ? atoi(argv[2]) : 4500;
  int extra = argc > 3 ? atoi(argv[3]) : 460;
#ifdef INCOMING
  Stream u(7, s, cap, extra);
  u.run();
#else
  Stream u(8, s, 0, extra);
  u.limitrow = cap;
  ifstream f("u" + to_string(s) + ".log");
  if (f.good())
    u.read("u" + to_string(s) + ".log");
  u.run();
#endif
}

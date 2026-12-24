// Further translation ranks using the same signed vertical boundary.
#define VERTICAL_LIBRARY
#include "generic-eighteen.cpp"

int main() {
  verify(3, 11, 0);
  verify(1, 8, 1);
  verify(1, 9, 0);
  verify(1, 10, 1);
  verify(1, 7, 2);
  verify(1, 6, 3);
}

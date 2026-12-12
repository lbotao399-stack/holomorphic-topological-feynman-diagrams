// Independent exhaustive labeled symmetric integer matrices of row sum three.
// This program reads no graph archive and performs no isomorphism reduction.
#include <array>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <stdexcept>
using namespace std;
int n;
int remaining_degree[10]{};
unsigned adjacency[10]{};
uint64_t complete_arrays = 0, connected_arrays = 0, biconnected_arrays = 0;

bool connected(int omitted = -1) {
  const unsigned full = ((1u << n) - 1) & ~(omitted < 0 ? 0u : 1u << omitted);
  unsigned reached = full & -full;
  unsigned pending = reached;
  while (pending) {
    unsigned bit = pending & -pending;
    pending ^= bit;
    int vertex = __builtin_ctz(bit);
    unsigned fresh = adjacency[vertex] & full & ~reached;
    reached |= fresh;
    pending |= fresh;
  }
  return reached == full;
}

void rows(int vertex);
void entries(int vertex, int future, int needed) {
  if (needed == 0) {
    // All later row entries are zero. Residual degree must fit the future.
    for (int j = vertex + 1; j < n; j++)
      if (remaining_degree[j] > 2 * (n - vertex - 2)) return;
    rows(vertex + 1);
    return;
  }
  if (future == n) return;
  int available = 0;
  for (int j = future; j < n; j++) available += min(2, remaining_degree[j]);
  if (available < needed) return;
  int limit = min(min(2, remaining_degree[future]), needed);
  for (int multiplicity = 0; multiplicity <= limit; multiplicity++) {
    remaining_degree[future] -= multiplicity;
    if (multiplicity) {
      adjacency[vertex] |= 1u << future;
      adjacency[future] |= 1u << vertex;
    }
    entries(vertex, future + 1, needed - multiplicity);
    if (multiplicity) {
      adjacency[vertex] ^= 1u << future;
      adjacency[future] ^= 1u << vertex;
    }
    remaining_degree[future] += multiplicity;
  }
}
void rows(int vertex) {
  if (vertex == n) {
    complete_arrays++;
    if (!connected()) return;
    connected_arrays++;
    for (int omitted = 0; omitted < n; omitted++) if (!connected(omitted)) return;
    biconnected_arrays++;
    return;
  }
  entries(vertex, vertex + 1, remaining_degree[vertex]);
}
int main(int argc, char **argv) {
  n = argc == 2 ? atoi(argv[1]) : 10;
  if (n < 2 || n > 10 || n % 2) throw runtime_error("even core vertex count from two through ten required");
  for (int j = 0; j < n; j++) remaining_degree[j] = 3;
  rows(0);
  cout << "{\"core_vertices\":" << n << ",\"complete_arrays\":" << complete_arrays
       << ",\"connected_arrays\":" << connected_arrays
       << ",\"biconnected_arrays\":" << biconnected_arrays << "}\n";
}

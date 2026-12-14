// Endpoint orientations, split-tree frequencies and the marked embedding count.
// Use the seven/eight point tests and S3 actions of the moving bound.
// No candidate disks are supplied to that sweep. Only its states are needed.
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wreturn-type"
#define main unused_moving_driver
#include "envelope.cpp"
#undef main
#pragma GCC diagnostic pop

constexpr int ORBITS = 55239;
using Set = bitset<ORBITS>;
Set keep[112];
long long loss[ORBITS];
int price_by_tree[1 << 19];

// Each internal vertex contributes bit 1 followed by three ordered subtrees.
// Each empty leaf contributes one bit 0, read least significant bit first.
int tree(int const *p, int n, int a, int b, int c) {
  if (!n) return 0;
  if (n == 1) return 1;
  int h = p[0], counts[3]{}, group[3][6];
  for (int i = 1; i < n; i++) {
    int t = p[i];
    bool x = orient(h, b, t), y = orient(c, h, t), z = orient(a, h, t);
    bool first = x && y, second = !y && z, third = !z && !x;
    assert(first + second + third == 1);
    int g = first ? 0 : (second ? 1 : 2);
    group[g][counts[g]++] = t;
  }
  int X = tree(group[0], counts[0], h, b, c);
  int Y = tree(group[1], counts[1], a, h, c);
  int Z = tree(group[2], counts[2], a, b, h);
  return 1 + 2 * X + (Y << (3 * counts[0] + 2)) +
         (Z << (3 * (counts[0] + counts[1]) + 3));
}

void orientations() {
  int u = 0;
  for (int i = 0; i < 8; i++)
    for (int j = i+1; j < 8; j++)
      for (int k = j+1; k < 8; k++) {
        number[i][j][k] = u++;
        (k == 7 ? extension : bases).push_back({i,j,k});
      }
  array<int, 7> ord{0,1,2,3,4,5,6};
  u = 0;
  do {
    for (int i = 0; i < 7; i++)
      for (int j = 0; j < 7; j++)
        if (ord[i] < ord[j]) less_rank[i][j].set(u);
    for (auto [i,j,k] : bases) {
      int x = ord[i] > ord[j], y = ord[i] > ord[k], z = ord[j] > ord[k];
      for (int v : {0,1})
        if ((x!=y) + (y!=z) + (x!=v) <= 1) allowed[number[i][j][k]][v].set(u);
    }
    u++;
  } while (next_permutation(ord.begin()+1,ord.end()));
  Ranks all;
  all.set();
  visit(0,Disks{},all);
  assert(base_count==24698 && states.size()==330948 && compatible==2930040);
}

int main() {
  for (int &p : prices) cin >> p;
  for (int &p : area) cin >> p;
  for (int i = 0; i < 1428; i++) {
    int id, value;
    cin >> id >> value;
    assert(id > 0 && id < (1<<19));
    price_by_tree[id] = value;
  }
  assert(cin);
  orientations();
  int orbit_count = 0;
  for (auto const &[key,state] : states) {
    for (int j = 0; j < 56; j++) bits[j] = (key >> j) & 1;
    array<int,3> sides{0,7,8};
    bool first = true;
    long long score = 0;
    do {
      Key s = change(sides[0],sides[1],sides[2]);
      if (s < key) { first = false; break; }
      score -= states.at(s).price;
    } while (next_permutation(sides.begin(),sides.end()));
    if (!first) continue;
    score -= 6 * bonus();
    array<int,6> order{1,2,3,4,5,6};
    do {
      score -= 6LL * price_by_tree[tree(order.data(),6,0,7,8)];
    } while (next_permutation(order.begin(),order.end()));
    assert(orbit_count < ORBITS);
    for (int i=0; i<56; i++) keep[2*i+bits[i]].set(orbit_count);
    loss[orbit_count++] = score;
  }
  assert(orbit_count == ORBITS);
  int m, records=0;
  while (cin >> m) {
    int x;
    Set possible;
    possible.set();
    while (cin >> x && x) {
      assert(abs(x)<=56);
      possible &= keep[2*(abs(x)-1) + (x>0)];
    }
    assert(cin && m>=1 && m<=6);
    for (size_t i=possible._Find_first(); i<ORBITS; i=possible._Find_next(i))
      loss[i] += 10000LL*m;
    records++;
  }
  cout << records << " " << orbit_count << " " << *max_element(loss,loss+ORBITS) << "\n";
}

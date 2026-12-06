// Count strictly convergent K5 scalar assignments fixed by each S5 cycle type.
// The identity permutation also emits every lexicographically minimal orbit.
#include <algorithm>
#include <array>
#include <iostream>
#include <map>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>

using Powers = std::array<int, 10>;
using Permutation = std::array<int, 5>;
using EdgeMap = std::array<int, 10>;

std::array<std::pair<int,int>, 10> edges;
int index_of[5][5];
std::vector<EdgeMap> actions;
std::vector<std::array<int,3>> triangles;
std::vector<std::array<int,6>> cliques;
std::vector<std::array<int,6>> cotrees;

EdgeMap edge_map(const Permutation& p) {
    EdgeMap image;
    for (int e = 0; e < 10; ++e) {
        auto [u,v] = edges[e];
        image[e] = index_of[p[u]][p[v]];
    }
    return image;
}

std::string cycle_type(const Permutation& p) {
    std::array<bool,5> seen{};
    std::string sizes;
    for (int i = 0; i < 5; ++i) {
        if (seen[i]) continue;
        int size = 0;
        for (int j = i; !seen[j]; j = p[j]) {
            seen[j] = true;
            ++size;
        }
        sizes.push_back('0'+size);
    }
    std::sort(sizes.begin(), sizes.end());
    return sizes;
}

void setup() {
    int e = 0;
    for (int i = 0; i < 5; ++i)
        for (int j = i+1; j < 5; ++j) {
            edges[e] = {i,j};
            index_of[i][j] = index_of[j][i] = e++;
        }
    Permutation p{0,1,2,3,4};
    do { actions.push_back(edge_map(p)); } while (std::next_permutation(p.begin(),p.end()));
    for (int i = 0; i < 5; ++i)
        for (int j = i+1; j < 5; ++j)
            for (int k = j+1; k < 5; ++k)
                triangles.push_back({index_of[i][j],index_of[i][k],index_of[j][k]});
    for (int v = 0; v < 5; ++v) {
        std::array<int,6> clique;
        int k = 0;
        for (int i = 0; i < 10; ++i)
            if (edges[i].first != v && edges[i].second != v) clique[k++] = i;
        cliques.push_back(clique);
    }
    for (int mask = 0; mask < (1<<10); ++mask) {
        if (__builtin_popcount(static_cast<unsigned>(mask)) != 4) continue;
        Permutation component{0,1,2,3,4};
        std::array<int,6> complement;
        int k = 0;
        for (int i = 0; i < 10; ++i) {
            if (!(mask & (1<<i))) { complement[k++] = i; continue; }
            auto [u,v] = edges[i];
            int old = component[u], joined = component[v];
            std::replace(component.begin(),component.end(),old,joined);
        }
        if (std::all_of(component.begin(),component.end(),[&](int c){return c==component[0];}))
            cotrees.push_back(complement);
    }
    if (cotrees.size() != 125) throw std::logic_error("wrong K5 spanning-tree count");
}

bool converges(const Powers& a, int q) {
    for (const auto& t : triangles)
        if (a[t[0]]+a[t[1]]+a[t[2]] <= q) return false;
    for (const auto& s : cliques) {
        int sum=0;
        for (int e : s) sum += a[e];
        if (sum <= 3*q) return false;
    }
    return true;
}

bool minimal(const Powers& a) {
    if (!std::is_sorted(a.begin(),a.begin()+4) || a[0] != *std::min_element(a.begin(),a.end())) return false;
    for (const auto& p : actions) {
        for (int i = 0; i < 10; ++i) {
            if (a[p[i]] < a[i]) return false;
            if (a[p[i]] > a[i]) break;
        }
    }
    return true;
}

struct FixedAssignments {
    int q;
    bool emit;
    Powers powers{};
    std::vector<std::vector<int>> cycles;
    long long count=0, representatives=0;

    FixedAssignments(int level, const Permutation& p, bool output) : q(level), emit(output) {
        auto perm = edge_map(p);
        std::array<bool,10> seen{};
        for (int i = 0; i < 10; ++i) {
            if (seen[i]) continue;
            std::vector<int> cycle;
            for (int j = i; !seen[j]; j = perm[j]) {
                seen[j]=true;
                cycle.push_back(j);
            }
            cycles.push_back(cycle);
        }
    }
    void fill(size_t pos, int total, int remaining) {
        if (pos == cycles.size()) {
            if (total != 0 || !converges(powers,q)) return;
            ++count;
            if (emit && minimal(powers)) {
                ++representatives;
                std::cout<<"A";
                for (int x : powers) std::cout<<' '<<x;
                std::cout<<'\n';
            }
            return;
        }
        int length = cycles[pos].size();
        int rest = remaining-length;
        for (int x=1; x<q; ++x) {
            int residual=total-length*x;
            if (residual<rest || residual>(q-1)*rest) continue;
            for (int e : cycles[pos]) powers[e]=x;
            fill(pos+1,residual,rest);
        }
    }
};

long long packed(const Powers& a) {
    long long value=0;
    for (int x : a) value=(value<<4)+x;
    return value;
}

long long canonical_code(const Powers& a) {
    long long best=packed(a);
    for (const auto& p : actions) {
        if (a[p[0]] > (best>>36)) continue;
        long long code=0;
        for (int i : p) code=(code<<4)+a[i];
        if (code<best) best=code;
    }
    return best;
}

void dimension_rows() {
    Powers a;
    while (std::cin>>a[0]) {
        for (int j=1;j<10;++j) if (!(std::cin>>a[j])) throw std::runtime_error("truncated powers");
        std::cout<<packed(a);
        for (const auto& complement : cotrees) {
            auto raised=a;
            for (int e : complement) ++raised[e];
            std::cout<<' '<<canonical_code(raised);
        }
        std::cout<<'\n';
    }
}

int main(int argc,char** argv) {
    if (argc!=2) return 2;
    std::ios::sync_with_stdio(false);
    std::cin.tie(nullptr);
    setup();
    if (std::string(argv[1])=="--shifts") {dimension_rows(); return 0;}
    int q=std::stoi(argv[1]);
    if (q<2 || q>9) return 2;
    std::map<std::string,std::pair<int,Permutation>> classes;
    Permutation p{0,1,2,3,4};
    do {
        auto& entry=classes[cycle_type(p)];
        ++entry.first;
        entry.second=p;
    } while (std::next_permutation(p.begin(),p.end()));
    long long total=0, orbit_count=0;
    for (const auto& [type, data] : classes) {
        auto [multiplicity, element] = data;
        FixedAssignments fixed(q,element,type=="11111");
        fixed.fill(0,6*q,10);
        total+=multiplicity*fixed.count;
        orbit_count+=fixed.representatives;
        std::cout<<"F "<<type<<' '<<multiplicity<<' '<<fixed.count<<'\n';
    }
    if (total!=120*orbit_count) throw std::runtime_error("Burnside count and scalar representatives differ");
    std::cout<<"T "<<orbit_count<<'\n';
}

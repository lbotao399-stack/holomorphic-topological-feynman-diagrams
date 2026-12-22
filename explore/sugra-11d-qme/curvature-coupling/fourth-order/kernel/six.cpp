// Lower bounds on the balanced planar differential from length six to seven.
// g++ -std=c++17 -O3 six.cpp -o six && ./six
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <random>
#include <vector>

using namespace std;
constexpr unsigned prime = 1009;
using Point = array<unsigned,2>;

Point sum(Point a, Point b) {
    return {(a[0]+b[0])%prime, (a[1]+b[1])%prime};
}

unsigned bracket(Point a, Point b) {
    return (a[0]*b[1]+prime*prime-a[1]*b[0])%prime;
}

unsigned inverse(unsigned a) {
    unsigned b=1;
    for (unsigned i=prime-2; i; i/=2) {
        if (i&1) b=b*a%prime;
        a=a*a%prime;
    }
    return b;
}

template<int N>
struct Echelon {
    using Row = array<unsigned,N>;
    array<Row,N> pivot{};
    int rank=0;

    bool insert(Row v) {
        for (int i=0; i<N; ++i) {
            unsigned c=v[i];
            if (!c) continue;
            if (!pivot[i][i]) {
                unsigned x=inverse(c);
                for (int j=i;j<N;++j) pivot[i][j]=x*v[j]%prime;
                ++rank;
                return true;
            }
            for (int j=i;j<N;++j) v[j]=(v[j]+(prime-c)*pivot[i][j])%prime;
        }
        return false;
    }
};

struct Permutation {
    int sign;
    array<int,6> slot;
};

vector<Permutation> permutations() {
    vector<Permutation> out;
    array<int,6> p{0,1,2,3,4,5};
    do {
        int sign=1;
        for (int i=0;i<6;++i)
            for (int j=i+1;j<6;++j) if (p[i]>p[j]) sign=-sign;
        out.push_back({sign,p});
    } while (next_permutation(p.begin(),p.end()));
    return out;
}

// Each graph represents a product of D brackets, repeated edges allowed.
template<int D>
struct Graph {
    array<int,D> a,b;
    void sample(mt19937& rng) {
        array<int,6> valence;
        do {
            valence.fill(0);
            // Stars and bars, including parallel edges.
            int e=0, i=0, j=1;
            for (int w=D+14;w>0;--w) {
                if (int(rng()%w)<D-e) {
                    a[e]=i; b[e]=j; ++e;
                    ++valence[i]; ++valence[j];
                } else if (++j==6) {
                    ++i; j=i+1;
                }
            }
        } while (*min_element(valence.begin(),valence.end())<3);
    }
};

// Three residues multiply without 32-bit overflow.
static_assert(uint64_t(prime)*prime*prime < (uint64_t(1)<<32));
template<int D>
inline unsigned product(const unsigned* const* edge,int t) {
    if constexpr (D==1) return edge[0][t];
    else if constexpr (D==2) return edge[0][t]*edge[1][t]%prime;
    else return product<D-2>(edge,t)*edge[D-2][t]*edge[D-1][t]%prime;
}

template<int N>
struct Samples {
    using Row = array<unsigned,N>;
    // All collapsed lists, stored across N independent balanced evaluations.
    struct Collapse {
        array<Row,36> det;
        Row multiplier;
    };
    array<Collapse,21> lists{};
    vector<Permutation> perms=permutations();

    explicit Samples(mt19937& rng) {
        for (int t=0;t<N;++t) {
            array<Point,7> p{};
            Point total{};
            for (int i=0;i<6;++i) {
                p[i]={unsigned(rng()%prime),unsigned(rng()%prime)};
                total=sum(total,p[i]);
            }
            p[6]={(prime-total[0])%prime,(prime-total[1])%prime};
            int index=0;
            for (int i=0;i<7;++i) for (int j=i+1;j<7;++j) {
                auto& list=lists[index++];
                unsigned w=bracket(p[i],p[j]);
                list.multiplier[t]=((i+j)&1) ? (prime-w)%prime : w;
                array<Point,6> q{};
                q[0]=sum(p[i],p[j]);
                int m=1;
                for (int k=0;k<7;++k) if (k!=i && k!=j) q[m++]=p[k];
                for (int a=0;a<6;++a) for (int b=0;b<6;++b)
                    list.det[6*a+b][t]=bracket(q[a],q[b]);
            }
        }
    }

    template<int D>
    Row alternate(const Collapse& list,const Graph<D>& g) const {
        Row out{};
        for (const auto& perm:perms) {
            const unsigned* edge[D];
            for (int i=0;i<D;++i)
                edge[i]=list.det[6*perm.slot[g.a[i]]+perm.slot[g.b[i]]].data();
            if (perm.sign==1) {
                for (int t=0;t<N;++t) out[t]+=product<D>(edge,t);
            } else {
                for (int t=0;t<N;++t) out[t]+=prime-product<D>(edge,t);
            }
        }
        for (auto& x:out) x%=prime;
        return out;
    }
};

template<int K,int N,int target>
void run() {
    mt19937 rng(12345+K);
    static Samples<N> samples(rng);
    static Echelon<N> screen,image;
    int attempts=0;
    while (image.rank<target && attempts<16000) {
        ++attempts;
        Graph<2*K+4> g;
        g.sample(rng);
        auto first=samples.alternate(samples.lists[0],g);
        // Screening only discards candidates. No injectivity is assumed.
        if (!screen.insert(first)) continue;
        array<unsigned,N> row{};
        array<array<unsigned,N>,21> values{};
        values[0]=first;
        #ifdef _OPENMP
        #pragma omp parallel for
        #endif
        for (int i=1;i<21;++i) values[i]=samples.alternate(samples.lists[i],g);
        for (int i=0;i<21;++i) {
            const auto& list=samples.lists[i];
            for (int t=0;t<N;++t) row[t]+=list.multiplier[t]*values[i][t];
        }
        for (auto& x:row) x%=prime;
        image.insert(row);
    }
    cout<<"k "<<K<<" prime "<<prime<<" samples "<<N<<" candidates "<<attempts
        <<" screened in "<<screen.rank<<" image rank "<<image.rank<<endl;
    if (image.rank!=target) exit(1);
}

int main() {
    run<6,96,64>();
    run<7,224,178>();
    run<8,448,406>();
    run<9,864,824>();
}

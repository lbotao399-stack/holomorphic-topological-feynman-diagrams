// Grounded Gaussian test for independent paired-source densities.
// Input per line: graph number, included source mask, nineteen vertex pairs.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <random>

namespace {
constexpr int prime = 1000003;
using Z = std::int64_t;
Z reduce(Z x) { return x % prime; }
Z inverse(Z a) {
    assert(a);
    Z y = 1;
    for (int j = prime-2; j; j /= 2, a = reduce(a*a))
        if (j & 1) y = reduce(y*a);
    return y;
}
template <int rows, int cols>
using Matrix = std::array<std::array<Z,cols>,rows>;

// Each null vector has value one at its own free column and zero
// at the others. Return det[A; coordinate rows at free columns].
template <int R, int N>
Z kernel(Matrix<R,N> a, Matrix<N-R,N>& z) {
    int r=0, piv[R]{}, free[N-R]{}, h=0;
    Z sign=1;
    for (int j=0;j<N;++j) {
        int i=r;
        while (i<R && !a[i][j]) ++i;
        if (i==R) {
            if (h==N-R) return 0;
            free[h++]=j;
            continue;
        }
        if (i!=r) { std::swap(a[i],a[r]); sign=-sign; }
        if (h&1) sign=-sign;
        sign=reduce(sign*a[r][j]);
        Z v=inverse(a[r][j]);
        for (auto& x:a[r]) x=reduce(x*v);
        for (int b=0;b<R;++b) if (b!=r && a[b][j]) {
            Z scale=a[b][j];
            for (int s=0;s<N;++s) a[b][s]=reduce(a[b][s]-scale*a[r][s]);
        }
        piv[r++]=j;
    }
    assert(h==N-R && r==R);
    for (int k=0;k<h;++k) {
        z[k][free[k]]=1;
        for (int i=0;i<R;++i) z[k][piv[i]]=-a[i][free[k]];
    }
    return sign;
}

int u[19], v[19];
Matrix<6,19> cycle;
Matrix<19,14> response;
std::array<Z,19> conductance;

bool solve() {
    Matrix<13,26> lap{};
    for (int i=0;i<13;++i) {
        lap[i][13+i]=1;
        for (int j=0;j<13;++j) {
            Z s=0;
            for (int e=0;e<19;++e)
                s+=conductance[e]*((u[e]==i)-(v[e]==i))*((u[e]==j)-(v[e]==j));
            lap[i][j]=reduce(s);
        }
    }
    for (int j=0;j<13;++j) {
        int i=j;
        while (i<13 && !lap[i][j]) ++i;
        if (i==13) return false;
        std::swap(lap[i],lap[j]);
        Z a=inverse(lap[j][j]);
        for (auto& x:lap[j]) x=reduce(x*a);
        for (int r=0;r<13;++r) if (r!=j) {
            Z b=lap[r][j];
            for (int k=j;k<26;++k) lap[r][k]=reduce(lap[r][k]-b*lap[j][k]);
        }
    }
    for (int e=0;e<19;++e) for (int i=0;i<13;++i) {
        auto entry=[&](int vertex) {return vertex==13?0:lap[vertex][13+i];};
        response[e][i]=reduce(entry(u[e])-entry(v[e]));
    }
    return true;
}

Z wick(int k) {
    Matrix<12,18> hol{};
    // First marked vertex paired with k. The other pair can be
    // in either order since reversing an axis affects six rows.
    int i=1;
    while (i==k) ++i;
    for (int e=1;e<19;++e) {
        Z currents[2]={response[e][10]-response[e][10+k],
                       response[e][10+i]-response[e][10+6-k-i]};
        for (int r=0;r<12;++r)
            hol[r][e-1]=reduce(reduce(currents[r/6]*conductance[e])*cycle[r%6][e]);
    }
    Matrix<6,18> z{};
    Z scale=kernel<12,18>(hol,z);
    if (!scale) return 0;
    // Each remaining real entry is a linear form in vertex potentials.
    Matrix<36,14> a{}, b{};
    for (int h=0;h<36;++h) for (int e=1;e<19;++e) {
        Z x=reduce(reduce(cycle[h/6][e]*z[h%6][e-1])*conductance[e]);
        a[h][u[e]]+=x;
        a[h][v[e]]-=x;
        for (int j=0;j<13;++j) b[h][j]+=x*response[e][j];
    }
    Matrix<36,36> gram{};
    for (int h=0;h<36;++h) {
        for (auto& w:b[h]) w=reduce(w);
        for (int m=0;m<36;++m) {
            Z s=0;
            for (int j=0;j<13;++j) s+=a[m][j]*b[h][j];
            gram[h][m]=reduce(s);
        }
    }
    std::array<int,6> p{0,1,2,3,4,5};
    Z val=0;
    do {
        int r[6], sign=1;
        for (int i=0;i<6;++i) {
            r[i]=6*i+p[i];
            for (int j=0;j<i;++j) if (p[j]>p[i]) sign=-sign;
        }
        // Wick with six factors by first choosing the partner of row zero.
        Z m=0;
        for (int j=1;j<6;++j) {
            int f[4], k=0;
            for (int t=1;t<6;++t) if (t!=j) f[k++]=r[t];
            auto [a,b,c,d]=f;
            Z two=gram[a][b]*gram[c][d]+gram[a][c]*gram[b][d]+gram[a][d]*gram[b][c];
            m+=gram[r[0]][r[j]]*reduce(two);
        }
        val+=sign*m;
    } while (std::next_permutation(p.begin(),p.end()));
    return (reduce(reduce(val)*scale)+prime)%prime;
}
}

int main() {
    std::mt19937 random(2039);
    int id,mask;
    while (std::cin>>id>>mask) {
        Matrix<13,19> incidence{};
        cycle={};
        for (int e=0;e<19;++e) {
            std::cin>>u[e]>>v[e];
            if (u[e]<13) incidence[u[e]][e]=1;
            if (v[e]<13) incidence[v[e]][e]=-1;
        }
        assert(std::cin);
        Z minor=kernel<13,19>(incidence,cycle);
        assert(minor);
        std::cout<<id;
        for (int j=0;j<3;++j) {
            do {
                for (auto& x:conductance) x=1+random()%(prime-1);
            } while (!solve());
            for (int k=1;k<=3;++k)
                if (mask>>k&1) std::cout<<' '<<wick(k);
        }
        std::cout<<'\n';
    }
}

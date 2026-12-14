// Four-share Jacobians via a grounded Laplacian of size seven.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <random>
#include <vector>

using F = std::uint32_t;
constexpr F p = 65521;
F reciprocal[p];

inline F plus_mod(F a, F b) {
    F z = a+b;
    return z < p ? z : z-p;
}
inline F minus_mod(F a, F b) {
    return a >= b ? a-b : a+(p-b);
}
inline F times_mod(F a, F b) { return a*b % p; }
static_assert(std::uint64_t(p-1)*(p-1) <= UINT32_MAX);

using Point = std::array<F,4>;
using Input = std::array<int,12>;
using Matrix = std::array<std::array<F,15>,15>;

F det(Matrix m) {
    F d = 1;
    for (int j=0; j<15; j++) {
        int i=j;
        while (i<15 && !m[i][j]) ++i;
        if (i==15) return 0;
        if (i!=j) {
            std::swap(m[i],m[j]);
            d=p-d;
        }
        d=times_mod(d,m[j][j]);
        F a=reciprocal[m[j][j]];
        for (int k=j+1; k<15; k++) if (m[k][j]) {
            F b=times_mod(a,m[k][j]);
            for (int l=j+1; l<15; l++)
                m[k][l]=minus_mod(m[k][l],times_mod(b,m[j][l]));
        }
    }
    return d;
}

using Table = std::vector<std::vector<F>>;
int rank(Table &t) {
    const int d=t.size();
    int r=0;
    for (int j=0; j<d && r<d; j++) {
        int i=r;
        while (i<d && !t[i][j]) ++i;
        if (i==d) continue;
        std::swap(t[i],t[r]);
        const F a=reciprocal[t[r][j]];
        for (int k=r+1; k<d; k++) {
            F w=times_mod(a,t[k][j]);
            for (int l=j+1; l<d; l++)
                t[k][l]=minus_mod(t[k][l],times_mod(w,t[r][l]));
        }
        ++r;
    }
    return r;
}

struct Chart {
    Input u,v;
    std::array<int,4> pin;
    std::array<int,5> chord;

    // Fill one row at fixed conductances, grounding vertex 7.
    bool fill(std::mt19937 &gen, const std::vector<Point> &points, std::vector<F> &out) {
        F g[12];
        std::array<std::array<F,15>,8> L = {};
        for (int e=0; e<12; e++) {
            int a=u[e], b=v[e];
            g[e]=1+gen()%(p-1);
            L[a][a]=plus_mod(L[a][a],g[e]);
            L[b][b]=plus_mod(L[b][b],g[e]);
            L[a][b]=minus_mod(L[a][b],g[e]);
            L[b][a]=L[a][b];
        }
        for (int j=0; j<7; j++) L[j][j+8]=1;
        for (int j=0; j<7; j++) {
            int k=j;
            while(k<7 && !L[k][j]) ++k;
            if (k==7) return false;
            std::swap(L[k],L[j]);
            F a=reciprocal[L[j][j]];
            for (int l=j; l<15; l++) L[j][l]=times_mod(a,L[j][l]);
            for (int i=0; i<7; i++) if (i!=j) {
                F b=L[i][j];
                for (int l=j; l<15; l++) L[i][l]=minus_mod(L[i][l],times_mod(b,L[j][l]));
            }
        }
        F Z[12][8]={}, W[12][5];
        for (int e=0; e<12; e++)
            for (int j=0; j<7; j++)
                Z[e][j]=times_mod(g[e],minus_mod(L[u[e]][j+8],L[v[e]][j+8]));
        for (int e=0; e<12; e++) for (int i=0; i<5; i++) {
            const int c=chord[i];
            W[e][i]=minus_mod(c==e,minus_mod(Z[c][u[e]],Z[c][v[e]]));
        }
        Matrix m={};
        for (int j=0; j<4; j++) for (int i=0; i<5; i++)
            for (int k=0; k<3; k++)
                m[j][3*i+k]=(j==3 ? minus_mod(0,W[pin[j]][i]) : (k==j ? W[pin[j]][i] : 0));
        for (std::size_t s=0; s<points.size(); s++) {
            for (int e=1; e<12; e++) {
                F y[4];
                for (int j=0; j<4; j++) {
                    F a=Z[e][u[pin[j]]], b=Z[e][v[pin[j]]];
                    y[j]=plus_mod(a,times_mod(points[s][j],minus_mod(b,a)));
                }
                for (int k=0; k<3; k++) {
                    F h=minus_mod(y[3],y[k]);
                    for (int i=0; i<5; i++) m[3+e][3*i+k]=times_mod(W[e][i],h);
                }
            }
            out[s]=det(m);
        }
        return true;
    }
};

int main() {
    for (F a=2; a*a<=p; a++) if (!(p%a)) return 2;
    reciprocal[1]=1;
    for (F a=2; a<p; a++) {
        reciprocal[a]=minus_mod(0,times_mod(p/a,reciprocal[p%a]));
        if (times_mod(a,reciprocal[a])!=1) return 3;
    }
    int id,d;
    while (std::cin>>id>>d) {
        Chart c;
        for (int e=0; e<12; e++) std::cin>>c.u[e]>>c.v[e];
        for (auto &e:c.pin) std::cin>>e;
        for (auto &e:c.chord) std::cin>>e;
        if (!std::cin || d<1 || d>630) return 4;
        std::mt19937 gen(34201+id);
        std::vector<Point> points(d);
        for (auto &t:points) for (auto &x:t) x=gen()%p;
        Table matrix(d,std::vector<F>(d));
        for (auto &row:matrix) while (!c.fill(gen,points,row)) {}
        std::cout<<id<<" "<<d<<" "<<rank(matrix)<<std::endl;
    }
    return 0;
}

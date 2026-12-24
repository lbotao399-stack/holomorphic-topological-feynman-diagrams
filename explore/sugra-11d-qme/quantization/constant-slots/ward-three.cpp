// Cyclic projections of the (7,4,4) Specht module in Young seminormal coordinates.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdio>
#include <map>
#include <vector>

constexpr int n = 15, prime = 31, columns = 1710, targets = 9009;
using Tableau = std::array<short,n>;
std::map<Tableau, int> index_of;
std::vector<Tableau> tableaux;
int shape[3] = {7,4,4};

void enumerate(Tableau t, int j) {
    if (j==0) {
        index_of[t]=tableaux.size();
        tableaux.push_back(t);
        return;
    }
    for (int i=0; i<3; i++) {
        if (!shape[i] || (i<2 && shape[i]<=shape[i+1])) continue;
        --shape[i];
        t[j-1]=short(shape[i]-i);
        enumerate(t,j-1);
        ++shape[i];
    }
}

int inverse(int d) {
    for(int i=1;i<prime;i++) if ((i*d%prime+prime)%prime==1) return i;
    assert(false);
    return 0;
}

struct Swap {int i,j,u;};

int main() {
    enumerate({}, n);
    const int N=tableaux.size();
    assert(N==25025 && index_of.size()==N);
    std::vector<Swap> swaps;
    for(int j=0;j<n-1;j++) for(int i=0;i<N;i++) {
        Tableau t=tableaux[i];
        assert((i<targets)==(t.back()==6));
        int d=t[j+1]-t[j];
        if(d==1) continue;
        if(d==-1) {
            swaps.push_back({i,i,0});
            continue;
        }
        std::swap(t[j],t[j+1]);
        int k=index_of.at(t);
        if(k>i) swaps.push_back({i,k,inverse(d)});
    }

    // These columns only propose a basis. The Python replay checks its rank.
    std::vector<short> matrix(N*columns);
    long long seed=12345;
    for(auto &v:matrix) {
        seed=seed*48271%2147483647;
        v=short(seed%prime);
    }
    const auto initial=matrix;
    FILE *f=fopen("parts.bin","wb");
    if(!f) return 1;
    std::vector<unsigned char> block(targets*columns);
    for(int k=0;k<n;k++) {
        std::copy_n(matrix.begin(),block.size(),block.begin());
        if(fwrite(block.data(),1,block.size(),f)!=block.size()) return 1;
        for(auto [i,j,u]:swaps) {
            short *x=&matrix[i*columns], *y=&matrix[j*columns];
            if(i==j) {
                for(int h=0;h<columns;h++) x[h]=(prime-x[h])%prime;
                continue;
            }
            for(int h=0;h<columns;h++) {
                const int l=x[h],r=y[h],t=u*(prime+l-r)%prime;
                x[h]=(t+r)%prime;
                y[h]=(t+l)%prime;
            }
        }
    }
    assert(matrix==initial);
    return fclose(f)!=0;
}

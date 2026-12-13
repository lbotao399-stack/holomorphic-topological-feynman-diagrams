// Evaluate linear functionals on the relative six-vector current space.
// Only the basis columns and arbitrary test waves enter this program.
#include <algorithm>
#include <array>
#include <cassert>
#include <iostream>
#include <limits>
#include <numeric>
#include <vector>

using namespace std;
using Wave = array<long long, 5>;
using Order = array<int, 6>;
using Symbol = array<int, 15>;
using Wide = __int128_t;

template <size_t N> int parity(const array<int,N> &p){
    int s=1;
    for(size_t i=0;i<N;i++)
        for(size_t j=0;j<i;j++) if(p[i]<p[j]) s=-s;
    return s;
}

long long determinant(const array<Wave,5> &a){
    array<int,5> p{0,1,2,3,4};
    Wide value=0;
    do {
        Wide product=parity(p);
        for(int i=0;i<5;i++) product*=a[i][p[i]];
        value+=product;
    } while(next_permutation(p.begin(),p.end()));
    assert(value > -65536 && value < 65536);
    return static_cast<long long>(value);
}

int main(){
    ios::sync_with_stdio(false);
    cin.tie(nullptr);
    int n;
    cin >> n;
    vector<Symbol> columns(n);
    for(auto &c:columns) for(auto &j:c) cin >> j;
    array<Wave,13> rows;
    while(cin >> rows[0][0]){
        for(int j=1;j<65;j++) cin >> rows[j/5][j%5];
        assert(cin);
        for(auto &r:rows) for(auto a:r) assert(-65536<=a && a<=65536);
        long long pair[6][6];
        for(int i=0;i<6;i++) for(int j=0;j<6;j++){
            pair[i][j]=inner_product(rows[i+6].begin(),rows[i+6].end(),rows[j].begin(),0LL);
            assert(abs(pair[i][j])<4096);
            if(i==j) assert(!pair[i][j]);
        }
        // One of the two determinants includes the test covector in its last row.
        long long minor[128]={};
        for(int key=0;key<128;key++) if(__builtin_popcount(key)==5){
            array<Wave,5> matrix;
            int j=0;
            for(int i=0;i<=6;i++) if(key>>i&1) matrix[j++]=rows[i==6?12:i];
            minor[key]=determinant(matrix);
            assert(abs(minor[key])<65536);
        }
        vector<Wide> output(n);
        Order perm{0,1,2,3,4,5};
        do {
            int sign=parity(perm);
            long long v[6][6];
            for(int i=0;i<6;i++) for(int j=0;j<6;j++) v[i][j]=pair[perm[i]][perm[j]];
            for(int t=0;t<2;t++){
                array<int,5> left{perm[0],perm[1],perm[2],perm[3],perm[4]};
                array<int,4> right{perm[0],perm[1],perm[2],perm[t?5:3]};
                int a=0,b=64;
                for(int i:left) a+=1<<i;
                for(int i:right) b+=1<<i;
                Wide d=sign*parity(left)*parity(right)*minor[a]*minor[b];
                if(!d) continue;
                for(int j=0;j<n;j++){
                    const auto &c=columns[j];
                    if((c[8]==5)!=bool(t)) continue;
                    Wide z=d;
                    for(int h=0;h<6 && z;h++) z*=v[h][c[h+9]];
                    output[j]+=z;
                }
            }
        } while(next_permutation(perm.begin(),perm.end()));
        for(auto z:output){
            assert(z>=numeric_limits<long long>::min() && z<=numeric_limits<long long>::max());
            cout << static_cast<long long>(z) << ' ';
        }
        cout << '\n';
    }
}

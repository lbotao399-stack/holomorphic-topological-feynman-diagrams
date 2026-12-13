// Relative Chevalley-Eilenberg differential on decomposable homogeneous vector jets.
// Input columns from orbits.py. Homogeneous inputs are u (p.z)^m / m!.
#include <algorithm>
#include <array>
#include <cassert>
#include <iostream>
#include <random>
#include <vector>
using namespace std;
using Vec = array<int,5>;
int P;
int mod(int x){ x %= P; return x<0 ? x+P : x; }
int inv(int x) {
    assert(x);
    static int table[1010]={};
    if(table[x]) return table[x];
    int v=1;
    for(int i=1;i<P-1;i++) v=mod(x*v);
    return table[x]=v;
}
int dot(Vec a,Vec b){
    int x=0;
    for(int i=0;i<5;i++) x+=a[i]*b[i];
    return mod(x);
}
Vec lin(int x,Vec a,int y,Vec b){
    for(int i=0;i<5;i++) a[i]=mod(x*a[i]+y*b[i]);
    return a;
}
int det(array<Vec,5> a){
    int z=1;
    for(int i=0;i<5;i++){
        int j=i;
        while(j<5 && !a[j][i]) j++;
        if(j==5) return 0;
        if(j!=i) { swap(a[i],a[j]); z=-z; }
        z=mod(z*a[i][i]);
        int v=inv(a[i][i]);
        for(j=i+1;j<5;j++) a[j]=lin(1,a[j],-mod(v*a[j][i]),a[i]);
    }
    return z;
}
// Coefficient of t^m via values at 0,...,degree.
int weight(int degree,int m,int x){
    int c[12]={1},d=1;
    for(int i=0;i<=degree;i++) if(i!=x){
        for(int j=degree;j>=0;j--) c[j]=mod((j?c[j-1]:0)-i*c[j]);
        d=mod(d*(x-i));
    }
    return mod(c[m]*inv(d));
}
int parity(vector<int> a){
    int s=1;
    for(size_t i=0;i<a.size();i++)for(size_t j=0;j<i;j++)if(a[i]<a[j])s=-s;
    return s;
}
struct Term {
    int column,sgn,mask1,mask2;
    array<int,6> target;
};
int main(){
    int q,current,n,tests;
    cin>>P>>q>>current>>n>>tests;
    assert(P==251 || P==1009);
    mt19937 gen(1213);
    auto vector5=[&](){Vec a;for(int &x:a)x=gen()%P;return a;};
    vector<vector<int>> columns(n,vector<int>(10-current+q));
    for(auto &col:columns)for(int &x:col)cin>>x;
    vector<vector<Term>> groups(12);
    // For each ordered jet profile precompute the compatible alternations.
    for(int g=0;g<12;g++){
        int count;cin>>count;
        if(!count) continue;
        vector<int> deg(q);
        for(int &x:deg) cin>>x;
        for(int j=0;j<n;j++){
            auto &col=columns[j];
            vector<int> assignment(q);
            for(int i=0;i<q;i++)assignment[i]=i;
            do {
                vector<int> degrees(q);
                for(int v:col) degrees[assignment[v]]++;
                if(degrees!=deg)continue;
                Term t{j,parity(assignment),0,0,{}};
                for(int k=0;k<q;k++) t.target[assignment[k]]=assignment[col[10-current+k]];
                for(int h=0;h<2;h++){
                    vector<int> indices;
                    for(int k=h*5;k<(h+1)*5-h*current;k++)indices.push_back(assignment[col[k]]);
                    if(h && current) indices.push_back(q);
                    t.sgn*=parity(indices);
                    for(int k:indices)(h?t.mask2:t.mask1)|=1<<k;
                }
                groups[g].push_back(t);
            }while(next_permutation(assignment.begin(),assignment.end()));
        }
    }
    while(tests--){
        vector<int> orders(q+1);
        for(int &x:orders)cin>>x;
        vector<Vec> p(q+1),u(q+1);
        for(int i=0;i<=q;i++){
            do p[i]=vector5(); while(!p[i][0]);
            u[i]=vector5();u[i][0]=0;
            u[i][0]=mod(-dot(p[i],u[i])*inv(p[i][0]));
            assert(!dot(p[i],u[i]));
        }
        Vec c=vector5();
        vector<int> row(n);
        for(int i=0;i<=q;i++)for(int j=i+1;j<=q;j++){
            int g;cin>>g;
            if(g<0 || groups[g].empty()) continue;
            array<Vec,7> a,b;
            int pos=1;
            for(int k=0;k<=q;k++)if(k!=i && k!=j){a[pos]=p[k];b[pos++]=u[k];}
            a[q]=c;
            int degree=orders[i]+orders[j];
            for(int x=0;x<=degree;x++){
                int scale=weight(degree,orders[j],x)*((i+j)%2?-1:1);
                if(!scale)continue;
                a[0]=lin(1,p[i],x,p[j]);
                b[0]=lin(x*dot(p[j],u[i]),u[j],-dot(p[i],u[j]),u[i]);
                int pairing[6][6],minor[128]={};
                for(int k=0;k<q;k++)for(int l=0;l<q;l++)pairing[k][l]=dot(b[k],a[l]);
                for(int mask=0;mask<(1<<(q+1));mask++)if(__builtin_popcount(mask)==5){
                    array<Vec,5> r;int l=0;
                    for(int k=0;k<=q;k++)if(mask>>k & 1)r[l++]=a[k];
                    minor[mask]=det(r);
                }
                for(auto &t:groups[g]){
                    int y=minor[t.mask1]*minor[t.mask2]%P;
                    for(int k=0;k<q;k++) y=y*pairing[k][t.target[k]]%P;
                    row[t.column]=mod(row[t.column]+scale*t.sgn*y);
                }
            }
        }
        for(int x:row)cout<<x<<' ';
        cout<<'\n';
    }
    assert(cin);
}

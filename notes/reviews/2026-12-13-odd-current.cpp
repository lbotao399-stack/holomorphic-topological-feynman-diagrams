// Test the relative differential on vector fields u (exp(p.z)-1).
// Build full labelled contractions, quotient by signed simultaneous relabeling,
// and accumulate their values without separating homogeneous orders.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <random>
#include <unordered_set>
#include <vector>
using namespace std;
constexpr int P = 1229;
using V = array<int,5>;
using Slots = array<V,7>;
using Map = array<int,6>;
struct Word {
    int a, b, left, right, parity;
};
using Orbit = vector<Word>;

int mod(int a) { return (a % P + P) % P; }
int inv(int a) {
    static int table[P]={0};
    if (!table[1]) {
        table[1]=1;
        for(int i=2;i<P;i++) table[i]=mod(-(P/i)*table[P%i]);
    }
    assert(a && mod(a*table[a])==1);
    return table[a];
}
int dot(V a, V b){ return mod(inner_product(a.begin(),a.end(),b.begin(),0)); }
int image(int mask,const Map &p,int q,int &sign){
    int out=0;
    for(int i=q-1;i>=0;i--) if(mask>>i&1) {
        if(__builtin_popcount(out & ((1<<p[i])-1))&1) sign=-sign;
        out|=1<<p[i];
    }
    return out;
}
int label(Word w){
    return ((w.a*64+w.b)*216+w.left)*216+w.right;
}
Word change(int a,int b,const Map &f,const Map &p,int q) {
    Map g{};
    for(int i=0;i<q;i++) g[p[i]]=p[f[i]];
    Word w{};
    w.parity=1;
    image((1<<q)-1,p,q,w.parity);
    w.a=image(a,p,q,w.parity);
    w.b=image(b,p,q,w.parity);
    w.left=g[0]+6*g[1]+36*g[2];
    w.right=g[3]+6*g[4]+36*g[5];
    return w;
}

vector<Orbit> orbits(int q,int cur){
    vector<Orbit> ans;
    unordered_set<int> seen;
    Map p{};
    iota(p.begin(),p.end(),0);
    int maps=1;
    for(int i=0;i<q;i++) maps*=q;
    for(int key=0;key<maps;key++){
        Map f{},count{};
        bool bad=false;
        int z=key;
        for(int i=0;i<q;i++){
            f[i]=z%q; z/=q;
            count[f[i]]++;
            bad|=f[i]==i;
        }
        if(bad) continue;
        for(int a=0;a<(1<<q);a++)if(__builtin_popcount(a)==5)
        for(int b=0;b<(1<<q);b++)if(__builtin_popcount(b)==5-cur){
            bool valid=true;
            for(int i=0;i<q;i++) valid&=count[i]+(a>>i&1)+(b>>i&1)>=2;
            if(!valid) continue;
            int first=label(change(a,b,f,p,q));
            if(seen.count(first)) continue;
            Orbit orbit;
            do{
                Word w=change(a,b,f,p,q);
                if(w.parity<0 && label(w)==first) valid=false;
                if(seen.insert(label(w)).second) orbit.push_back(w);
            }while(next_permutation(p.begin(),p.begin()+q));
            if(valid) ans.push_back(move(orbit));
        }
    }
    return ans;
}

// Determinants of ordered sublists by exterior multiplication.
int wedge(const Slots &a,int mask) {
    int d[32]={1};
    for(int i=0;i<7;i++) if(mask>>i&1){
        for(int t=31;t>=1;t--){
            int z=0;
            for(int k=0;k<5;k++) if(t>>k&1){
                int sign=__builtin_popcount(t>>(k+1))%2?-1:1;
                z+=sign*a[i][k]*d[t^(1<<k)];
            }
            d[t]=mod(z);
        }
        d[0]=0;
    }
    return d[31];
}
void add(const Slots &p,const Slots &u,const V &mark,int weight,int q,int cur,
         const vector<Orbit> &cols,vector<int> &row){
    Slots a=p;
    a[q]=mark;
    int det[64]={},aux[64]={},pair[6][6]={},left[216],right[216];
    for(int i=0;i<q;i++)for(int j=0;j<q;j++)
        pair[i][j]=dot(p[j],u[i]);
    if(q==5) pair[5][0]=1;
    for(int i=0;i<216;i++){
        left[i]=pair[0][i%6]*pair[1][(i/6)%6]%P*pair[2][i/36]%P;
        right[i]=pair[3][i%6]*pair[4][(i/6)%6]%P*pair[5][i/36]%P;
    }
    for(int i=0;i<(1<<q);i++){
        if(__builtin_popcount(i)==5) det[i]=wedge(a,i);
        if(__builtin_popcount(i)==5-cur) aux[i]=wedge(a,i|(cur<<q));
    }
    for(size_t j=0;j<cols.size();j++){
        int y=0;
        for(Word w:cols[j]){
            int c=det[w.a]*aux[w.b]%P;
            y+=w.parity*(c*left[w.left]%P)*right[w.right];
        }
        // At most 720 terms of magnitude at most 1228^2.
        row[j]=mod(row[j]+(y%P)*weight);
    }
}
vector<int> differential(const Slots &p,const Slots &u,const V &c,
                         int q,int cur,const vector<Orbit> &cols,vector<int> &action){
    vector<int> row(cols.size());
    for(int i=0;i<=q;i++){
        Slots a{},b{};
        int s=0,r=0;
        for(int j=0;j<=q;j++) if(i!=j){
            s+=dot(p[j],u[i]);
            a[r]=p[j]; b[r++]=u[j];
        }
        add(a,b,c,(i%2?-1:1)*mod(s),q,cur,cols,row);
        // The tangent fiber representation is minus the linear jet.
        if(cur) add(a,b,p[i],(i%2?1:-1)*dot(c,u[i]),q,cur,cols,action);
        for(int j=i+1;j<=q;j++){
            r=1;
            for(int l=0;l<=q;l++) if(l!=i && l!=j){
                a[r]=p[l]; b[r++]=u[l];
            }
            int v=dot(p[j],u[i]),w=dot(p[i],u[j]);
            for(int k=0;k<5;k++){
                a[0][k]=mod(p[i][k]+p[j][k]);
                b[0][k]=mod(v*u[j][k]-w*u[i][k]);
            }
            assert(dot(a[0],b[0])==0);
            add(a,b,c,(i+j)%2?-1:1,q,cur,cols,row);
        }
    }
    return row;
}
int certificate(vector<vector<int>> rows,const vector<int> &cols){
    int d=1,n=cols.size();
    for(int i=0;i<n;i++){
        int j=i;
        while(j<n && !rows[j][cols[i]]) ++j;
        assert(j<n);
        if(i!=j){ swap(rows[i],rows[j]); d=-d; }
        int a=rows[i][cols[i]];
        d=mod(d*a);
        for(int k=i+1;k<n;k++){
            int z=mod(rows[k][cols[i]]*inv(a));
            for(int l=i;l<n;l++)
                rows[k][cols[l]]=mod(rows[k][cols[l]]-z*rows[i][cols[l]]);
        }
    }
    return d;
}
void run(int q,int cur,int target){
    mt19937 rnd(20261213+2*q+cur);
    auto cols=orbits(q,cur);
    vector<vector<int>> pivot(cols.size()),raw,brackets;
    vector<int> indices;
    int tests=q==6?145:target;
    for(int row=0;row<tests;row++){
        Slots p{},u{};
        V c{};
        for(int &x:c) x=rnd()%P;
        for(int i=0;i<=q;i++){
            for(int &x:p[i]) x=rnd()%P;
            // This transverse vector has a literal integral lift.
            for(int j=0;j<5;j++)for(int k=j+1;k<5;k++){
                int a=rnd()%P;
                u[i][j]=mod(u[i][j]+a*p[i][k]);
                u[i][k]=mod(u[i][k]-a*p[i][j]);
            }
            assert(dot(p[i],u[i])==0);
        }
        vector<int> action(cols.size());
        auto v=differential(p,u,c,q,cur,cols,action);
        brackets.push_back(v);
        for(size_t i=0;i<v.size();i++) v[i]=mod(v[i]+action[i]);
        raw.push_back(v);
        for(size_t i=0;i<v.size();i++) if(v[i]){
            if(pivot[i].empty()){
                indices.push_back(i);
                pivot[i]=v;
                break;
            }
            int scale=mod(v[i]*inv(pivot[i][i]));
            for(size_t j=i;j<v.size();j++)v[j]=mod(v[j]-scale*pivot[i][j]);
        }
    }
    int det=certificate(raw,indices);
    assert(det && (int)indices.size()==target);
    int control=0;
    for(size_t i=0;i<cols.size();i++){
        int j=control;
        while(j<tests && !brackets[j][i]) ++j;
        if(j==tests) continue;
        swap(brackets[j],brackets[control]);
        int a=inv(brackets[control][i]);
        for(int k=control+1;k<tests;k++){
            int scale=mod(a*brackets[k][i]);
            for(size_t l=i;l<cols.size();l++)
                brackets[k][l]=mod(brackets[k][l]-scale*brackets[control][l]);
        }
        control++;
    }
    assert(control==tests);
    cout<<"{\"arity\":"<<q<<",\"current\":"<<cur<<",\"prime\":"<<P
        <<",\"tests\":"<<tests<<",\"without_action\":"<<control
        <<",\"orbits\":"<<cols.size()<<",\"rank\":"<<indices.size()
        <<",\"minor\":"<<det<<",\"columns\":[";
    for(int i=0;i<target;i++)cout<<(i?",":"")<<indices[i];
    cout<<"]}"<<flush;
}
int main(){
    cout<<"[";
    run(5,0,7); cout<<",";
    run(5,1,24); cout<<",";
    run(6,1,140);
    cout<<"]\n";
}

// Eight balanced waves. Output one row of even Pfaffians per successful permutation.
// Compile without -DNDEBUG. All field elements in arrays are in 0,...,250.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <vector>
using namespace std;

constexpr int P=251;
int mod(int x){x%=P;return x<0?x+P:x;}
int inv(int x){assert(x);int a=1;for(int i=0;i<8;i++){if(((P-2)>>i)&1)a=a*x%P;x=x*x%P;}return a;}
template<size_t M> using Row=array<int,M>;
template<size_t N,size_t M> using Mat=array<Row<M>,N>;
using V=Row<5>;
using Ferm=Row<48>;
using Perm=Row<8>;
const Mat<8,5> mom={{
    {1,0,0,0,0},{0,1,0,0,0},{0,0,1,0,0},{0,0,0,1,0},{0,0,0,0,1},
    {3,7,11,17,31},{5,13,23,43,67},{-9,-21,-35,-61,-99}
}};
const Mat<8,5> pol={{
    {0,2,3,5,7},{6,0,4,3,1},{3,-2,0,4,5},{1,2,3,0,4},
    {2,5,7,8,0},{0,3,5,1,6},{1,11,17,2,13},{7,19,23,29,4}
}};
int dot(V a,V b){int v=0;for(int i=0;i<5;i++)v+=a[i]*b[i];return mod(v);}
template<size_t M> void sub(Row<M>& a,int c,const Row<M>& b){
    if(c)for(size_t i=0;i<M;i++)a[i]=mod(a[i]-c*b[i]);
}
template<size_t N,size_t M> bool pivot(Mat<N,M>& a,int i,int j){
    int k=i;
    while(k<int(N)&&!a[k][j])k++;
    if(k==int(N))return false;
    swap(a[i],a[k]);int u=inv(a[i][j]);
    for(auto &x:a[i])x=x*u%P;
    for(int l=0;l<int(N);l++)if(l!=i)sub(a[l],a[l][j],a[i]);
    return true;
}
template<size_t M> int pair_form(const Row<M>& x,const Row<M>& y){
    int z=0;
    for(size_t i=0;i<M/2;i++)z+=x[i]*y[M/2+i]+x[M/2+i]*y[i];
    return mod(z);
}
template<size_t N,size_t M> void check_null(const Mat<N,M>& a){
    for(auto &x:a)for(auto &y:a)assert(pair_form(x,y)==0);
}

// Local frame for ker p. A local two-form has entries along 01,02,03
// and 23,31,12. Multiplying the second triple by the oriented pivot
// puts the anticommutator in unit hyperbolic form.
struct Slot {
    int k,vol;
    Row<4> j;
    Mat<4,5> basis{};
    void init(int i){
        V p=mom[i]; k=0;while(!p[k])k++;
        vol=mod(p[k]*(k%2?-1:1));
        int d=0;
        for(int l=0;l<5;l++)if(l!=k){
            j[d]=l;basis[d][l]=1;
            basis[d][k]=mod(-p[l]*inv(mod(p[k])));d++;
        }
    }
    Row<4> restrict_form(V x)const{
        Row<4> u{};for(int i=0;i<4;i++)u[i]=dot(basis[i],x);return u;
    }
    void wedge(Ferm& a,int i,Row<4> x,Row<4> y)const{
        for(int h=0;h<3;h++){
            int b=h+1,c=(h+1)%3+1,d=(h+2)%3+1;
            a[3*i+h]=mod(x[0]*y[b]-x[b]*y[0]);
            a[24+3*i+h]=mod(vol*(x[c]*y[d]-x[d]*y[c]));
        }
    }
    bool annihilator(Mat<24,48>& a,int i,V z,bool form)const{
        Row<4> x{};
        if(form)x=restrict_form(z);
        else{
            assert(!dot(z,mom[i]));
            for(int r=0;r<4;r++)x[r]=z[j[r]];
        }
        int l=0;while(l<4&&!x[l])l++;
        if(l==4)return false;
        Mat<3,4> y{};int c=0;
        for(int r=0;r<4;r++)if(r!=l){
            y[c][r]=1;
            if(!form)y[c][l]=mod(-x[r]*inv(x[l]));
            c++;
        }
        for(int r=0;r<3;r++)
            if(form)wedge(a[3*i+r],i,x,y[r]);
            else wedge(a[3*i+r],i,y[r],y[(r+1)%3]);
        return true;
    }
} slot[8];
Mat<10,48> totals{};
Row<24> order{};
Row<24> flip{};
Mat<14,14> shear{};
void reorder(Ferm& x){
    Ferm y=x;
    for(int i=0;i<24;i++)for(int b=0;b<2;b++)
        x[i+24*b]=y[order[i]+24*(b^flip[i])];
}

void init(){
    for(int i=0;i<8;i++)slot[i].init(i);
    int t=0;
    for(int j=0;j<5;j++)for(int k=j+1;k<5;k++){
        V e{},f{};e[j]=1;f[k]=1;
        for(int i=0;i<8;i++)slot[i].wedge(totals[t],i,slot[i].restrict_form(e),slot[i].restrict_form(f));
        t++;
    }
    check_null(totals);
    for(int i=0;i<24;i++)order[i]=i;
    int n=0;
    for(int j=0;j<24 && n<10;j++){
        int b=0;
        if(!pivot(totals,n,j)){
            if(!pivot(totals,n,j+24))continue;
            b=1;
        }
        swap(order[n],order[j]);flip[n]=b;
        for(auto &x:totals){
            if(b)swap(x[j],x[j+24]);
            swap(x[n],x[j]);swap(x[n+24],x[j+24]);
        }
        n++;
    }
    assert(n==10);
    for(int i=0;i<10;i++)for(int j=0;j<10;j++)assert(totals[i][j]==int(i==j));
    check_null(totals);
    uint32_t seed=123;
    for(int i=0;i<14;i++)for(int j=i+1;j<14;j++){
        seed=1664525u*seed+1013904223u;
        shear[i][j]=int(seed%P);shear[j][i]=mod(-shear[i][j]);
    }
}

bool build(const Perm& perm,int forms,Mat<24,48>& a){
    Mat<5,10> aug{};
    for(int i=0;i<5;i++){
        for(int j=0;j<5;j++)aug[i][j]=mod(mom[perm[i]][j]);
        aug[i][i+5]=1;
    }
    for(int i=0;i<5;i++)if(!pivot(aug,i,i))return false;
    for(int j=0;j<8;j++){
        int i=perm[j];V x{};
        bool form=j>=8-forms;
        for(int k=0;k<5;k++)for(int l=0;l<5;l++){
            int b=form?mom[perm[l]][k]:aug[k][5+l];
            x[k]=mod(x[k]+pol[j][l]*b);
        }
        if(!form&&j>=5){
            V v{};for(int k=0;k<5;k++)v[k]=aug[k][5];
            int s=dot(mom[i],v),t=dot(mom[i],x);
            for(int k=0;k<5;k++)x[k]=mod(x[k]*s-v[k]*t);
        }
        if(!slot[i].annihilator(a,i,x,form))return false;
    }
    for(auto &x:a)reorder(x);
    check_null(a);
    return true;
}

// Intersect the product annihilator with the orthogonal of the ten
// total operations. Project the intersection to the 28 remaining coordinates.
bool reduce(const Mat<24,48>& a,Mat<14,28>& b){
    Mat<24,58> c{};
    for(int i=0;i<24;i++){
        for(int j=0;j<10;j++)c[i][j]=pair_form(a[i],totals[j]);
        copy(a[i].begin(),a[i].end(),c[i].begin()+10);
    }
    for(int j=0;j<10;j++)if(!pivot(c,j,j))return false;
    for(int i=0;i<14;i++){
        Ferm x{};copy(c[i+10].begin()+10,c[i+10].end(),x.begin());
        for(int j=0;j<10;j++)sub(x,x[j],totals[j]);
        for(int j=0;j<10;j++)assert(!x[j]&&!pair_form(x,totals[j]));
        for(int j=0;j<14;j++){
            b[i][j]=x[j+10];b[i][j+14]=x[j+34];
        }
    }
    check_null(b);
    return true;
}
bool graph(Mat<14,28>& b,int parity){
    for(auto &x:b){
        if(parity)swap(x[0],x[14]);
        for(int j=0;j<14;j++){
            int z=x[j];
            for(int i=0;i<14;i++)z+=x[14+i]*shear[i][j];
            x[j]=mod(z);
        }
    }
    for(int i=0;i<14;i++)if(!pivot(b,i,i))return false;
    check_null(b);
    return true;
}

using Bytes=array<unsigned char,8192>;
void pfaffians(const Mat<14,28>& b,Bytes& row){
    // Index an even bitset by dropping bit zero. Expand along its least bit.
    row[0]=1;
    for(int k=1;k<8192;k++){
        int s=(k<<1)+__builtin_parity(unsigned(k));
        int i=__builtin_ctz(unsigned(s));s^=1<<i;
        int z=0,sign=1;
        for(int rest=s;rest;rest&=rest-1){
            int j=__builtin_ctz(unsigned(rest));
            z+=sign*b[i][14+j]*row[(s^(1<<j))>>1];
            sign=-sign;
        }
        row[k]=static_cast<unsigned char>(mod(z));
    }
}
int main(int argc,char** argv){
#ifdef NDEBUG
    return 2;
#endif
    if(argc!=3)return 2;
    int forms=atoi(argv[1]),want=atoi(argv[2]);
    assert(forms>=1&&forms<=4&&want>=1&&want<=40320);
    init();
    Perm p={0,1,2,3,4,5,6,7};vector<Perm> all;
    do{all.push_back(p);}while(next_permutation(p.begin(),p.end()));
    int count=0,parity=-1,tried=0;
    for(int i=0;i<40320&&count<want;i++){
        const auto& perm=all[(i*10007)%40320];tried++;
        Mat<24,48> a{};Mat<14,28> b{};
        if(!build(perm,forms,a)||!reduce(a,b))continue;
        if(parity<0){
            auto c=b;
            parity=graph(c,0)?0:1;
        }
        if(!graph(b,parity))continue;
        Bytes row{};pfaffians(b,row);
        if(fwrite(row.data(),1,row.size(),stdout)!=row.size())return 3;
        count++;
    }
    fprintf(stderr,"hard forms %d swap %d tried %d rows %d\n",forms,parity,tried,count);
    return count==want?0:1;
}

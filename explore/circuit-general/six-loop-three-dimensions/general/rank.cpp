// Exact characteristic-p tests for the leading branch-source coefficient.
#include <cstdint>
#include <algorithm>
#include <cassert>

using I = uint32_t;
using L = uint64_t;
static constexpr I p=1000003;
static I inv[p];

static inline I mul(I a,I b) { return (L(a)*b)%p; }

extern "C" void prepare(int count,const int8_t *digits,I *response) {
  inv[1]=1;
  for(I i=2;i<p;++i) inv[i]=p-mul(p/i,inv[p%i]);
  for(int row=0;row<count;++row,digits+=9,response+=37) {
    // Complete graph, conductance g_01=1. Ground vertex 4.
    int d[4][4]={};
    int k=0;
    for(int a=0;a<4;++a) for(int b=a+1;b<5;++b,++k) {
      int g=k==0 ? 1 : 1+digits[k-1];
      d[a][a]+=g;
      if(b!=4) {d[b][b]+=g; d[a][b]-=g; d[b][a]-=g;}
    }
    I A[4][8]={};
    for(int i=0;i<4;++i){
      for(int j=0;j<4;++j) A[i][j]=(d[i][j]+p)%p;
      A[i][i+4]=1;
    }
    I determinant=1;
    for(int i=0;i<4;++i){
      I pivot=A[i][i];
      assert(pivot!=0);
      determinant=mul(determinant,pivot);
      for(int j=i;j<8;++j) A[i][j]=mul(A[i][j],inv[pivot]);
      for(int h=0;h<4;++h) if(h!=i) {
        I r=p-A[h][i];
        for(int j=i;j<8;++j) A[h][j]=(A[h][j]+L(r)*A[i][j])%p;
      }
    }
    I cube=mul(determinant,mul(determinant,determinant));
    response[0]=mul(cube,cube);
    k=1;
    for(int a=0;a<4;++a) for(int b=a+1;b<5;++b) if(a!=0||b!=1) {
      for(int j=4;j<8;++j)
        response[k++]=(A[a][j]+p-(b==4?0:A[b][j]))%p;
    }
  }
}

static I determinant(I A[9][9]) {
  I result=1;
  for(int j=0;j<9;++j) {
    if(A[j][j]==0){
      int k=j+1;
      for(;k<9&&A[k][j]==0;++k){}
      if(k==9) return 0;
      std::swap(A[j],A[k]);
      result=p-result;
    }
    result=mul(result,A[j][j]);
    I w=p-inv[A[j][j]];
    for(int k=j+1;k<9;++k) {
      I coeff=mul(w,A[k][j]);
      for(int i=j+1;i<9;++i) A[k][i]=(A[k][i]+L(coeff)*A[j][i])%p;
    }
  }
  return result;
}

extern "C" void values(int count,const I *response,const I *blocks,I factor,I *column) {
  for(int h=0;h<count;++h,response+=37) {
    I A[9][9];
    for(int j=0;j<9;++j) {
      const I *y=response+1+4*j;
      for(int i=0;i<9;++i) {
        const I *z=blocks+4*(9*j+i);
        A[i][j]=(L(z[0])*y[0]+L(z[1])*y[1]+L(z[2])*y[2]+L(z[3])*y[3])%p;
      }
    }
    column[h]=mul(mul(factor,response[0]),determinant(A));
  }
}

extern "C" void transform(int count,const I *lines,const I *transform,I *f) {
  // First values to mixed differences, then falling factorials to powers.
  for(int pass=0;pass<2;++pass,transform+=36) {
    for(int pos=0; pos<count;) {
      int n=lines[pos++];
      I input[6];
      for(int j=0;j<n;++j) input[j]=f[lines[pos+j]];
      for(int i=0;i<n;++i) {
        L acc=0;
        for(int j=0;j<n;++j) acc+=L(input[j])*transform[6*i+j];
        f[lines[pos+i]]=acc%p;
      }
      pos+=n;
    }
  }
}

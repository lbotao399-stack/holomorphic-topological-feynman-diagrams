// Marked disk 25, the lifted four-row interpolation grid.
// Compile with -DPRIME=p and write the four residues for each point.
#include <array>
#include <cassert>
#include <cstdio>
#include <algorithm>
#include <vector>

using namespace std;
#ifndef PRIME
#define PRIME 1073741789
#endif
struct F{
 int x;
 F(long long n=0){ x=n%PRIME;if (x<0)x+=PRIME;}
 F operator+(F v)const{int a=x+v.x;F b;b.x=a>=PRIME?a-PRIME:a;return b;}
 F operator-(F v)const{int a=x-v.x;F b;b.x=a<0?a+PRIME:a;return b;}
 F operator*(F v)const{return F((long long)x*v.x);}
 F pow(int n)const{F a=1,b=*this;while(n>0){if(n&1)a=a*b;b=b*b;n>>=1;}return a;}
 F inv()const{assert(x);return pow(PRIME-2);}
};

template<int N,int W>
F eliminate(F(&A)[N][W]){
 F s=1;
 for(int j=0;j<N;j++){
  int k=j;
  while(k<N&&!A[k][j].x)++k;
  if(k==N)return F(0);
  if(k!=j){swap(A[j],A[k]);s=F(0)-s;}
  s=s*A[j][j];
  F iv=A[j][j].inv();
  for(int l=j+1;l<W;l++) A[j][l]=A[j][l]*iv;
  for(int i=0;i<N;i++) if(i!=j&&A[i][j].x) {
    F q=A[i][j];
    for(int l=j+1;l<W;l++) A[i][l]=A[i][l]-q*A[j][l];
  }
 }
 return s;
}

int E[12][2]={{0,3},{0,4},{1,3},{1,5},{1,6},{2,4},{2,6},{3,4},{3,5},{4,5},{4,6},{5,6}};
int pivot[11]={0,1,2,3,4,5,6,8,7,9,10};
struct Entry{int a,b,c,j;F mult;};
vector<Entry> terms;
F C[12][4];
void memo(){
 for(int e=0;e<12;e++)for(int i=0;i<4;i++) C[e][i]=int(E[e][0]==i+3)-int(E[e][1]==i+3);
 for(int a=0;a<11;a++)for(int b=a+1;b<11;b++)for(int c=b+1;c<11;c++)for(int j=0;j<4;j++){
  F A[3][3];int k=0;
  for(int i=0;i<4;i++)if(i!=j){
    A[0][k]=C[a][i];A[1][k]=C[b][i];A[2][k++]=C[c][i];
  }
  // -orientation = 1; the order of the pivot columns contributes -1.
  F v=eliminate(A)*F((j&1)?1:-1);
  if(v.x)terms.push_back({a,b,c,j,v});
 }
}

void sample(int d0,int d1,int d2,int d3,int ell,int a,int b,int c){
 F B[4][3]={{a,1+(c==1),0},{1,0,b},{0,1+(c==2),0},{0,1,1}};
 // Column 1 uses (1,1,1), (2,1,1), (1,2,1) on nodes 3,5,6.
 F M[4][8]={{d0,-1,-1,0,1,0,0,0},{-1,d1,-1,-ell,0,1,0,0},{-1,-1,d2,-1,0,0,1,0},{0,-ell,-1,d3,0,0,0,1}};
 F det=eliminate(M);assert(det.x);
 F X[4][3],v[4],iv[4],N[4][4],Y[7][2];
 // U^5 = det(M)^5 times ten copies of each v. Remove the lift weights.
 F base=det.pow(5);
 Y[1][0]=1;Y[2][1]=1;
 for(int i=0;i<4;i++){
  for(int z=0;z<3;z++){
   for(int j=0;j<4;j++)X[i][z]=X[i][z]+M[i][j+4]*B[j][z];
   v[i]=v[i]+X[i][z];
  }
  iv[i]=v[i].inv();
  Y[i+3][0]=X[i][1]*iv[i];Y[i+3][1]=X[i][2]*iv[i];
  base=base*v[i].pow(2+(i==1));
 }
 for(int i=0;i<4;i++)for(int j=0;j<4;j++)N[i][j]=M[i][4+j]*iv[i]*iv[j];
 F H[8][11],A[12][4],R[12][12];
 for(int e=0;e<11;e++){
  int k=pivot[e];
  for(int i=0;i<4;i++)for(int z=0;z<2;z++)H[4*z+i][e]=C[k][i]*(Y[E[k][0]][z]-Y[E[k][1]][z]);
  for(int i=0;i<4;i++)for(int j=0;j<4;j++)A[e][i]=A[e][i]+C[e][j]*N[i][j];
 }
 // Pluecker coordinates from one null basis, with free columns 7,9,10.
 F d=eliminate(H); assert(d.x);
 F K[11][3];
 for(int i=0;i<8;i++)for(int j=0;j<3;j++)K[pivot[i]][j]=F(0)-H[i][8+j];
 for(int j=0;j<3;j++)K[pivot[8+j]][j]=1;
 for(int e=0;e<11;e++)for(int f=e+1;f<11;f++)for(int i=0;i<4;i++)R[e][f]=R[e][f]+A[e][i]*C[f][i];
 F total[4];
 for(auto& ent:terms){
   int a=ent.a,b=ent.b,c=ent.c,j=ent.j;
   F minor=0;
   for(int i=0;i<3;i++){
    int i1=(i+1)%3,i2=(i+2)%3;
    minor=minor+K[a][i]*(K[b][i1]*K[c][i2]-K[b][i2]*K[c][i1]);
   }
   F y=A[a][j],z=A[b][j],w=A[c][j];
   F r=F(2)*y*z*w-N[j][j]*(y*R[b][c]+z*R[a][c]+w*R[a][b]);
   total[j]=total[j]+minor*ent.mult*r;
 }
 // Divide by last length v2*v3. The marked weight adds 4.
 base=base*d*iv[2]*iv[3];
 for(int j=0;j<4;j++){
  int w=(base*v[j].pow(4)*total[j]).x;
  unsigned char raw[4];
  for(int i=0;i<4;i++) raw[i]=static_cast<unsigned char>(w >> (8*i));
  fwrite(raw,1,4,stdout);
 }
}
int main(){
 memo();
 for(int i=11;i<=15;i++)for(int j=11;j<=14;j++)for(int k=11;k<=15;k++)for(int l=11;l<=15;l++)
 for(int e=1;e<=8;e++)for(int a=1;a<=3;a++)for(int b=1;b<=3;b++)
 for(int c=0;c<3;c++)sample(i,j,k,l,e,a,b,c);
}

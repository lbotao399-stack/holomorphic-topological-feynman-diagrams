#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <vector>
#include <stdexcept>
constexpr double eps=0x1p-50,tiny=0x1p-1022;
double D(double x){return x-std::abs(x)*eps-tiny;}
std::vector<double> read(const char*f,size_t n){
 std::vector<double>x(n);std::ifstream in(f,std::ios::binary);
 if(!in.read((char*)x.data(),sizeof(double)*x.size())||in.peek()!=EOF)
   throw std::runtime_error("invalid exact binary64 row data");
 return x;
}
int main(int argc,char**argv){
 if(argc!=7)throw std::runtime_error("ni nj nk fx fy w");
 int I=std::atoi(argv[1]),J=std::atoi(argv[2]),K=std::atoi(argv[3]);
 for(int a:{I,J,K})if(a<1||a>3200)throw std::runtime_error("resource cap");
 auto x=read(argv[4],size_t(I)*K),yt=read(argv[5],size_t(J)*K),w=read(argv[6],size_t(I)*J);
 std::vector<double> y(size_t(K)*J),a(J);
 for(int j=0;j<J;j++)for(int k=0;k<K;k++)y[size_t(k)*J+j]=yt[size_t(j)*K+k];
 for(const auto*p:{&x,&y})for(double v:*p)
   if(v!=0&&(!(v>=1e-90)||v>1e20))throw std::runtime_error("normal positive dot envelope");
 for(double v:w)if(v<0||!std::isfinite(v)||v>1e20)throw std::runtime_error("positive pair weight envelope");
 const double disc=D(1-(K+8)*eps);
 double sum=0;
 for(int i=0;i<I;i++){
   std::fill(a.begin(),a.end(),0);
   for(int k=0;k<K;k++){
      double z=x[size_t(i)*K+k]; if(z==0)continue;
      const double* row=y.data()+size_t(k)*J;
      for(int j=0;j<J;j++)a[j]+=z*row[j];
   }
   for(int j=0;j<J;j++){
      if(!std::isfinite(a[j])||a[j]<0)throw std::runtime_error("invalid dot");
      double v=D(a[j]*disc);
      if(v>0&&w[size_t(i)*J+j]>0)sum=D(sum+std::max(0.,D(v*w[size_t(i)*J+j])));
   }
 }
 if(!(std::isfinite(sum)&&sum>=0))throw std::runtime_error("invalid sum");
 printf("%.17g\n",sum);
}

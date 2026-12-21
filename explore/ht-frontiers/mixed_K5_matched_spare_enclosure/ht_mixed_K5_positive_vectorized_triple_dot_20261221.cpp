#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <vector>
#include <stdexcept>
constexpr double eps=0x1p-50,tiny=0x1p-1022;
double D(double x){return x-std::abs(x)*eps-tiny;}
std::vector<double> read(const char* f,int n){
 std::vector<double> x(size_t(n)*n);
 std::ifstream in(f,std::ios::binary);
 if(!in.read((char*)x.data(),sizeof(double)*x.size())||in.peek()!=EOF)
   throw std::runtime_error("invalid exact binary64 row data");
 return x;
}
int main(int argc,char**argv){
 if(argc!=5)throw std::runtime_error("dim fx fy w");
 int L=std::atoi(argv[1]);if(L<1||L>2600)throw std::runtime_error("resource cap");
 auto x=read(argv[2],L),yt=read(argv[3],L),w=read(argv[4],L);
 std::vector<double> y(size_t(L)*L),a(L);
 for(int j=0;j<L;j++)for(int k=0;k<L;k++)y[size_t(k)*L+j]=yt[size_t(j)*L+k];
 for(const auto* p:{&x,&y})for(double v:*p)
   if(v!=0&&(!(v>=1e-90)||v>1e20))throw std::runtime_error("normal positive dot envelope");
 for(double v:w)if(v<0||!std::isfinite(v)||v>1e20)throw std::runtime_error("positive pair weight envelope");
 const double disc=D(1-(L+8)*eps);
 double sum=0;
 for(int i=0;i<L;i++){
   std::fill(a.begin(),a.end(),0);
   for(int k=0;k<L;k++){
      double z=x[size_t(i)*L+k]; if(z==0)continue;
      const double* row=y.data()+size_t(k)*L;
      for(int j=0;j<L;j++)a[j]+=z*row[j];
   }
   for(int j=0;j<L;j++){
      // Positive binary64 dot with at most 2L-1 rounded operations;
      // disc is a downward multiplier much more conservative than gamma_(2L).
      if(!std::isfinite(a[j])||a[j]<0)throw std::runtime_error("invalid dot");
      double v=D(a[j]*disc);
      if(v>0&&w[size_t(i)*L+j]>0)sum=D(sum+std::max(0.,D(v*w[size_t(i)*L+j])));
   }
 }
 if(!(std::isfinite(sum)&&sum>=0))throw std::runtime_error("invalid sum");
 printf("%.17g\n",sum);
}

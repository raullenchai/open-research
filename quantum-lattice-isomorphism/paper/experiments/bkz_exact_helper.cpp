// Native GMP exact arithmetic and 1024-bit Cholesky accelerator.
#include <gmpxx.h>
#include <iostream>
#include <vector>
#include <string>
#include <stdexcept>
using namespace std;
int main(int argc,char**argv){try{
 string mode=argv[1]; int n;cin>>n; vector<vector<mpq_class>> a(n,vector<mpq_class>(n));
 for(auto &r:a)for(auto &x:r){string s;cin>>s;x=mpq_class(s);x.canonicalize();}
 if(mode=="det"){
 vector<vector<mpz_class>> b(n,vector<mpz_class>(n));for(int i=0;i<n;i++)for(int j=0;j<n;j++){if(a[i][j].get_den()!=1)throw runtime_error("integer expected");b[i][j]=a[i][j].get_num();}
 mpz_class prev=1;int sign=1;for(int k=0;k<n-1;k++){int p=k;while(p<n&&b[p][k]==0)p++;if(p==n){cout<<0;return 0;}if(p!=k){swap(b[p],b[k]);sign=-sign;}mpz_class pivot=b[k][k];for(int i=k+1;i<n;i++){for(int j=k+1;j<n;j++){mpz_class v=b[i][j]*pivot-b[i][k]*b[k][j];if(!mpz_divisible_p(v.get_mpz_t(),prev.get_mpz_t()))throw runtime_error("Bareiss division");b[i][j]=v/prev;}b[i][k]=0;}prev=pivot;}cout<<sign*b[n-1][n-1]<<"\n";
 }else if(mode=="inv" || mode=="roundsolve"){
 vector<vector<mpz_class>> c(n,vector<mpz_class>(2*n));
 for(int i=0;i<n;i++){for(int j=0;j<n;j++){if(a[i][j].get_den()!=1)throw runtime_error("integer inverse expected");c[i][j]=a[i][j].get_num();}c[i][n+i]=1;}
 if(mode=="roundsolve")for(int i=0;i<n;i++)for(int j=0;j<n;j++)cin>>c[i][n+j];
 mpz_class prev=1;
 for(int k=0;k<n;k++){int p=k;while(p<n&&c[p][k]==0)p++;if(p==n)throw runtime_error("singular");if(p!=k)swap(c[p],c[k]);mpz_class pivot=c[k][k];
 for(int i=0;i<n;i++)if(i!=k){mpz_class t=c[i][k];for(int j=0;j<2*n;j++)if(j!=k){mpz_class v=pivot*c[i][j]-t*c[k][j];if(!mpz_divisible_p(v.get_mpz_t(),prev.get_mpz_t()))throw runtime_error("inverse Bareiss division");mpz_divexact(c[i][j].get_mpz_t(),v.get_mpz_t(),prev.get_mpz_t());}c[i][k]=0;}prev=pivot;}
 for(int i=0;i<n;i++){for(int j=0;j<n;j++){mpq_class v(c[i][n+j],c[i][i]);v.canonicalize();if(mode=="roundsolve"){mpz_class num=2*v.get_num()+v.get_den(),den=2*v.get_den(),rounded;mpz_fdiv_q(rounded.get_mpz_t(),num.get_mpz_t(),den.get_mpz_t());cout<<rounded<<" ";}else cout<<v<<" ";}cout<<"\n";}
 }else if(mode=="chol"){
 mpf_set_default_prec(1024);vector<vector<mpf_class>> l(n,vector<mpf_class>(n));
 for(int i=0;i<n;i++){for(int j=0;j<=i;j++){mpf_class v(a[i][j]);for(int k=0;k<j;k++)v-=l[i][k]*l[j][k];if(i==j){if(v<=0)throw runtime_error("not SPD / precision exhausted");mpf_sqrt(l[i][j].get_mpf_t(),v.get_mpf_t());}else l[i][j]=v/l[j][j];}}
 cout.precision(290);for(auto&r:l){for(auto&x:r)cout<<x<<" ";cout<<"\n";}
 }else throw runtime_error("unknown mode");
 }catch(const exception&e){cerr<<e.what();return 1;} }

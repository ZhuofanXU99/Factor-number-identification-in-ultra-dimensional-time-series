#define USE_FC_LEN_T
#include <Rcpp.h>
#include <R_ext/BLAS.h>
#include <R_ext/Lapack.h>
#include <vector>
#include <algorithm>
#include <cmath>
#include <omp.h>
#ifdef __FAST_MATH__
#error "No floating point reassociation"
#endif

// Allocate all R objects and LAPACK workspaces on the R thread. Workers only
// permute doubles and call the same single-threaded BLAS and LAPACK routines.
struct ModeJob {
 int id,dim,n,k,info=0,m=0,lwork,liwork;
 double *stack,*values,*vectors;
 std::vector<double> a,w;
 std::vector<int> iw,supp;
 void eig(int sz,int isz,double *work,int *iwork) {
   const double z=0.0; const int lo=1,hi=n;
   F77_CALL(dsyevr)("V","A","L",&n,a.data(),&n,&z,&z,&lo,&hi,&z,&m,values,vectors,&n,supp.data(),
                   work,&sz,iwork,&isz,&info FCONE FCONE FCONE);
 }
 void prepare(){
   a.resize((size_t)n*n);supp.resize(2*n);
   double opt;int iopt; eig(-1,-1,&opt,&iopt);
   if(info || opt<=0 || iopt<=0) Rcpp::stop("Invalid LAPACK workspace query");
   lwork=(int)opt;liwork=iopt;w.resize(lwork);iw.resize(liwork);
 }
 void run(const double *const data[],int nx,int ny,int nz,int nl){
   const int stride=(id==0?1:id==1?nx:nx*ny);
   for(int jj=0;jj<k;++jj) {
     const int base=(id==0?jj*nx:id==1?jj%nx+jj/nx*nx*ny:jj);
     double *s=stack+(size_t)n*jj;
     for(int lag=0;lag<nl;++lag) {
       const double *src=data[lag]+base;
       for(int u=0;u<dim;++u) s[u+lag*dim]=src[u*stride];
     }
   }
   const double one=1.,zero=0.;
   F77_CALL(dsyrk)("U","N",&n,&k,&one,stack,&n,&zero,a.data(),&n FCONE FCONE);
   for(int j=0;j<n;++j)for(int i=0;i<j;++i)a[j+(size_t)n*i]=a[i+(size_t)n*j];
   eig(lwork,liwork,w.data(),iw.data());
 }
};
// [[Rcpp::export]]
SEXP mode50_eig(SEXP xs) {
 Rcpp::List l(xs);if(l.size()!=10)Rcpp::stop("Only K=10");
 Rcpp::NumericVector x(l[0]);Rcpp::IntegerVector d=x.attr("dim");
 if(d.size()!=3)Rcpp::stop("Only 3-mode observations");
 int n0=d[0],n1=d[1],n2=d[2];
 if(n0<1 || n1<1 || n2<1 || n0>40 || n1>80 || n2>120)Rcpp::stop("Dimensions exceed validation scope");
 const double *data[10]; int len=n0*n1*n2;
 for(int j=0;j<10;++j){SEXP y=l[j];if(!Rf_isReal(y)||Rf_xlength(y)!=len)Rcpp::stop("Invalid lag shape");data[j]=REAL(y);}
 ModeJob job[3]; Rcpp::List result(3);
 for(int j=0;j<3;++j){
   ModeJob &b=job[j]; b.id=j;b.dim=d[j];b.n=b.dim*10;b.k=len/b.dim;
   if(b.k<=128 || b.k<=b.n) continue;
   Rcpp::NumericMatrix mat(Rcpp::no_init_matrix(b.n,b.k)),vec(Rcpp::no_init_matrix(b.n,b.n));
   Rcpp::NumericVector val(Rcpp::no_init(b.n));
   result[j]=Rcpp::List::create(mat,val,vec);
   b.stack=REAL(mat);b.values=REAL(val);b.vectors=REAL(vec);
   b.prepare();
 }
 #pragma omp parallel for schedule(static,1) num_threads(3)
 for(int j=0;j<3;++j)if(job[j].k>128 && job[j].k>job[j].n)job[j].run(data,n0,n1,n2,10);
 for(int j=0;j<3;++j)if(job[j].k>128 && job[j].k>job[j].n && (job[j].info || job[j].m!=job[j].n))Rcpp::stop("DSYEVR failed");
 return result;
}

/* LAPACK selected eigenvalues of exact GOE tridiagonals. No RNG in MEX.
 * mex -R2018a goe_top2_mex.c -lmwlapack
 * [top2,info] = goe_top2_mex(diagonal,off_diagonal), one sample per column.
 */
#include "mex.h"
#include "lapack.h"
#include <string.h>
void mexFunction(int nlhs,mxArray *plhs[],int nrhs,const mxArray *prhs[]){
 if(nrhs!=2||nlhs>2||!mxIsDouble(prhs[0])||!mxIsDouble(prhs[1])||mxIsComplex(prhs[0])||mxIsComplex(prhs[1])) mexErrMsgIdAndTxt("erv6:mex","Two real double matrices required.");
 mwSignedIndex n=(mwSignedIndex)mxGetM(prhs[0]),m=(mwSignedIndex)mxGetN(prhs[0]);
 if(n<2||mxGetM(prhs[1])!=(mwSize)(n-1)||mxGetN(prhs[1])!=(mwSize)m) mexErrMsgIdAndTxt("erv6:shape","Wrong tridiagonal dimensions.");
 double *a=mxGetDoubles(prhs[0]),*b=mxGetDoubles(prhs[1]);
 plhs[0]=mxCreateDoubleMatrix(2,m,mxREAL); double *out=mxGetDoubles(plhs[0]);
 if(nlhs==2) plhs[1]=mxCreateDoubleMatrix(1,m,mxREAL);
 double *d=mxMalloc(n*sizeof(double)),*e=mxMalloc(n*sizeof(double)),*w=mxMalloc(n*sizeof(double)),*work=mxMalloc(5*n*sizeof(double));
 mwSignedIndex *iw=mxMalloc(5*n*sizeof(mwSignedIndex)),*fail=mxMalloc(n*sizeof(mwSignedIndex));
 for(mwSignedIndex j=0;j<m;j++){
  memcpy(d,a+j*n,n*sizeof(double)); memcpy(e,b+j*(n-1),(n-1)*sizeof(double));
  char job='N',range='I'; double vl=0,vu=0,abstol=0,z=0;
  mwSignedIndex il=n-1,iu=n,nfound=0,ldz=1,info=0;
  dstevx(&job,&range,&n,d,e,&vl,&vu,&il,&iu,&abstol,&nfound,w,&z,&ldz,work,iw,fail,&info);
  if(info||nfound!=2) mexErrMsgIdAndTxt("erv6:lapack","dstevx failed.");
  out[2*j]=w[1];out[2*j+1]=w[0];
  if(nlhs==2) mxGetDoubles(plhs[1])[j]=(double)info;
 }
 mxFree(d);mxFree(e);mxFree(w);mxFree(work);mxFree(iw);mxFree(fail);
}

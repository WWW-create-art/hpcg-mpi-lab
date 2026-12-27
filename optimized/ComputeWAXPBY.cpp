
//@HEADER
// ***************************************************
//
// HPCG: High Performance Conjugate Gradient Benchmark
//
// Contact:
// Michael A. Heroux ( maherou@sandia.gov)
// Jack Dongarra     (dongarra@eecs.utk.edu)
// Piotr Luszczek    (luszczek@eecs.utk.edu)
//
// ***************************************************
//@HEADER

/*!
 @file ComputeWAXPBY.cpp

 HPCG routine
 */

#include "ComputeWAXPBY.hpp"
#include "ComputeWAXPBY_ref.hpp"
#include <functional>
#include <cassert>
#include <cstdint>
namespace {
template<bool dest_first>
inline void stripe(local_int_t n,double beta,const double * __restrict src,
                   double * __restrict dest){
  local_int_t k=0;
  for(;k<n && (reinterpret_cast<std::uintptr_t>(dest+k)&63u);++k)
    dest[k]=dest_first?dest[k]+beta*src[k]:src[k]+beta*dest[k];
  if(k==n)return;
  double *d=static_cast<double *>(__builtin_assume_aligned(dest+k,64));
  const double *a=src+k;
  n-=k;
  local_int_t i=0;
  for(;n-i>=16;i+=16){
    
    #pragma unroll
    for(int j=0;j<16;++j)
      d[i+j]=dest_first?d[i+j]+beta*a[i+j]:a[i+j]+beta*d[i+j];
  }
  for(;i<n;++i)d[i]=dest_first?d[i]+beta*a[i]:a[i]+beta*d[i];
}
template<bool dest_first>
void axpy_in_place(local_int_t n,double beta,const double * __restrict src,
                   double * __restrict dest){
  while(n>0){
    const local_int_t count=n>32768?32768:n;
    n-=count;
    stripe<dest_first>(count,beta,src+n,dest+n);
  }
}
}
/*!
  Routine to compute the update of a vector with the sum of two
  scaled vectors where: w = alpha*x + beta*y

  This routine calls the reference WAXPBY implementation by default, but
  can be replaced by a custom, optimized routine suited for
  the target system.

  @param[in] n the number of vector elements (on this processor)
  @param[in] alpha, beta the scalars applied to x and y respectively.
  @param[in] x, y the input vectors
  @param[out] w the output vector
  @param[out] isOptimized should be set to false if this routine uses the reference implementation (is not optimized); otherwise leave it unchanged

  @return returns 0 upon success and non-zero otherwise

  @see ComputeWAXPBY_ref
*/
int ComputeWAXPBY(const local_int_t n, const double alpha, const Vector & x,
    const double beta, const Vector & y, Vector & w, bool & isOptimized) {

  assert(n>=0 && x.localLength>=n && y.localLength>=n && w.localLength>=n);
  if(!n)return 0;
  const double *a=x.values,*b=y.values;
  double *z=w.values;
  auto partial=[&](const double *p){
    std::less<const double *> before;
    return p!=z && before(p,z+n) && before(z,p+n);
  };
  if(partial(a)||partial(b)){
    isOptimized=false;
    return ComputeWAXPBY_ref(n,alpha,x,beta,y,w);
  }
  if(alpha==1.0){
    if(z==a && z!=b)axpy_in_place<true>(n,beta,b,z);
    else if(z==b && z!=a)axpy_in_place<false>(n,beta,a,z);
    else for(local_int_t i=0;i<n;++i)z[i]=a[i]+beta*b[i];
  }else if(beta==1.0){
    for(local_int_t i=0;i<n;++i)z[i]=alpha*a[i]+b[i];
  }else{
    for(local_int_t i=0;i<n;++i)z[i]=alpha*a[i]+beta*b[i];
  }
  return 0;
}

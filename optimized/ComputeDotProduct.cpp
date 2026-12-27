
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
 @file ComputeDotProduct.cpp

 HPCG routine
 */

#include "ComputeDotProduct.hpp"
#include "ComputeDotProduct_ref.hpp"
#include <cassert>
#include <algorithm>
#ifndef HPCG_NO_MPI
#include <mpi.h>
#include "mytimer.hpp"
#endif
namespace {
template<bool same>
double dot16(local_int_t n,const double *x,const double *y){
  // All lanes are FP64. No alignment requirement, no padding, no omitted tail.
  alignas(64) double lanes[16]={};
  double tail=0.;
  const bool from_end=false;
  for(local_int_t remaining=n;remaining>0;){
    const local_int_t count=from_end?std::min<local_int_t>(remaining,4096):remaining;
    const local_int_t start=from_end?remaining-count:0;
    const local_int_t full=count-count%16;
    local_int_t i=0;
    for(;i<full;i+=16){
      const double *a=x+start+i;
      const double *b=same?a:y+start+i;
      #pragma unroll
      for(int j=0;j<16;++j)lanes[j]+=a[j]*b[j];
    }
    for(;i<count;++i)tail+=x[start+i]*(same?x[start+i]:y[start+i]);
    remaining-=count;
  }
  for(int step=8;step>0;step/=2)
    for(int j=0;j<step;++j)lanes[j]+=lanes[j+step];
  return lanes[0]+tail;
}
}


/*!
  Routine to compute the dot product of two vectors.

  This routine calls the reference dot-product implementation by default, but
  can be replaced by a custom routine that is optimized and better suited for
  the target system.

  @param[in]  n the number of vector elements (on this processor)
  @param[in]  x, y the input vectors
  @param[out] result a pointer to scalar value, on exit will contain the result.
  @param[out] time_allreduce the time it took to perform the communication between processes
  @param[out] isOptimized should be set to false if this routine uses the reference implementation (is not optimized); otherwise leave it unchanged

  @return returns 0 upon success and non-zero otherwise

  @see ComputeDotProduct_ref
*/
int ComputeDotProduct(const local_int_t n, const Vector & x, const Vector & y,
    double & result, double & time_allreduce, bool & isOptimized) {

  assert(n>=0 && x.localLength>=n && y.localLength>=n);
  double local_result=x.values==y.values?dot16<true>(n,x.values,x.values)
                                       :dot16<false>(n,x.values,y.values);

#ifndef HPCG_NO_MPI
  // Use MPI's reduce function to collect all partial sums
  double t0 = mytimer();
  double global_result = 0.0;
  MPI_Allreduce(&local_result, &global_result, 1, MPI_DOUBLE, MPI_SUM,
      MPI_COMM_WORLD);
  result = global_result;
  time_allreduce += mytimer() - t0;
#else
  time_allreduce += 0.0;
  result = local_result;
#endif

  return 0;
}

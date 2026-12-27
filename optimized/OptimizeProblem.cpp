#include "OptimizeProblem.hpp"
#include "ComputeMG.hpp"
#include "ComputeSPMV.hpp"
#include "ComputeRestriction_ref.hpp"
#include "ComputeProlongation_ref.hpp"
#include "ExchangeHalo.hpp"
#include <memory>
#include <vector>
#ifndef HPCG_NO_MPI
#include <mpi.h>
#endif
#include <algorithm>
namespace {
using I=local_int_t;
template<class J> struct Rows {
  std::vector<I> ptr;
  // Maximal runs distinguished by actual row cardinality. The full sparse
  // matrix (including all absolute indices and row pointers) stays intact.
  std::vector<I> ends;
  void runs(I width,int direction=0){
    for(I i=0;i+1<I(ptr.size());){
      auto usable=[&](I r) {
        if(ptr[r+1]-ptr[r]!=width)return false;
        if(!direction)return true;
        if(!r)return false;
        // Unroll short contiguous loads only when all actual column IDs agree.
        const J *z=col.data()+ptr[r]+(direction<0);
        for(I j=0;j<12;j+=3)
          if(z[j+1]-z[j]!=1||z[j+2]-z[j]!=2)return false;
        // Check the actual column before permitting loop-carried forwarding.
        if(direction>0)return col[ptr[r]+width-1]==r-1;
        return col[ptr[r]]==I(ptr.size())-1-r;
      };
      bool regular=usable(i);
      if(!regular){
        do{++i;}while(i+1<I(ptr.size())&&!usable(i));
        ends.push_back(-i);
        continue;
      }
      const I first=i;
      const J *base=col.data()+ptr[first];
      while(++i+1<I(ptr.size())){
        if(ptr[i+1]-ptr[i]!=width)break;
        const J *z=col.data()+ptr[i];
        bool ok=true;
        for(I t=0;t<width;++t)ok&=(z[t]-base[t]==(i-first)*direction);
        if(!ok)break;
      }
      ends.push_back(i);
    }
  }
  std::vector<J> col;
  std::vector<double> val;
  void add(I j,double v) {col.push_back(J(j)); val.push_back(v);}
  void start() {ptr.push_back(I(val.size()));}
  size_t bytes() const {return (ptr.capacity()+ends.capacity())*sizeof(I)+col.capacity()*sizeof(J)+val.capacity()*8;}
  // Prefetch by nonzero count, without a second row-pointer dependency.
  inline void stream(I i) const {
    if((i&15)==0 && size_t(i)+48<ptr.size())__builtin_prefetch(ptr.data()+i+48,0,3);
    narrowPrefetch(size_t(ptr[i])+208);
  }
  inline void narrowPrefetch(size_t k)const {
    if(k+8>=val.size())return;
    __builtin_prefetch(val.data()+k,0,0);
    __builtin_prefetch(val.data()+k+8,0,0);
    __builtin_prefetch(col.data()+k,0,0);
  }
  inline void warm(const I *p)const{
    if(ends.data()+ends.size()-p>3){
      I e=p[2],r=e>0?e:-e;
      const size_t k=size_t(ptr[r]);
      if(k<col.size())__builtin_prefetch(col.data()+k,0,3);
      if(k+12<col.size())__builtin_prefetch(col.data()+k+12,0,3);
    }
  }
  inline void valuesAhead(size_t k)const {
    if(k+8>=val.size())return;
    __builtin_prefetch(val.data()+k,0,0);
    __builtin_prefetch(val.data()+k+8,0,0);
  }
  inline void longer(I i) const {
    widePrefetch(size_t(ptr[i])+240);
  }
  inline void widePrefetch(size_t k)const {
    if(k+24>=val.size())return;
    __builtin_prefetch(val.data()+k,0,0);
    __builtin_prefetch(val.data()+k+8,0,0);
    __builtin_prefetch(val.data()+k+16,0,0);
    __builtin_prefetch(val.data()+k+24,0,0);
    __builtin_prefetch(col.data()+k,0,0);
    __builtin_prefetch(col.data()+k+16,0,0);
  }
  inline double dot(I i,const double *x) const {
    I k=ptr[i], n=ptr[i+1]-k;
    return product(k,n,x);
  }
  inline double product(I k,I n,const double *x)const {
    if (!n) return 0.;
    const double *v=val.data()+k;
    const J *c=col.data()+k;
    if(n==26) {
      double a=0,b=0,d=0,e=0;
      #pragma unroll
      for(int t=0;t<24;t+=4) {
        a+=v[t]*x[c[t]]; b+=v[t+1]*x[c[t+1]];
        d+=v[t+2]*x[c[t+2]];e+=v[t+3]*x[c[t+3]];
      }
      return ((a+b)+(d+e))+(v[24]*x[c[24]]+v[25]*x[c[25]]);
    }
    if(n==13) {
      double a=v[0]*x[c[0]], b=v[1]*x[c[1]], d=v[2]*x[c[2]], e=v[3]*x[c[3]];
      a+=v[4]*x[c[4]]; b+=v[5]*x[c[5]]; d+=v[6]*x[c[6]]; e+=v[7]*x[c[7]];
      a+=v[8]*x[c[8]]; b+=v[9]*x[c[9]]; d+=v[10]*x[c[10]]; e+=v[11]*x[c[11]];
      return ((a+b)+(d+e))+v[12]*x[c[12]];
    }
    double s=0;
    for(I j=0;j<n;++j)s+=v[j]*x[c[j]];
    return s;
  }
  // For eligible runs, pass the just solved degree of freedom in a scalar.
  // All columns and coefficients stay explicit. No implicit matrix values.
  template<bool backward,class F> inline void solve(double *x,F body)const{
    const I n=I(ptr.size())-1;
    I i=0;
    for(const I &end:ends){
      warm(&end);
      if(end<0){
        for(;i< -end;++i){stream(i);body(i,dot(i,x));}
        continue;
      }
      I k=ptr[i];
      const I first=i;
      const J *z=col.data()+k+int(backward);
      double last=x[backward?n-i:i-1];
      for(;i<end;++i,k+=13){
        valuesAhead(size_t(k)+208);
        const double *v=val.data()+k;
        I dX=backward?first-i:i-first;
        const double *a0=x+z[0]+dX,*a1=x+z[3]+dX,*a2=x+z[6]+dX,*a3=x+z[9]+dX;
        double a=(backward?v[12]*a3[2]:v[0]*a0[0]),b=v[1]*(backward?a0[0]:a0[1]),d=v[2]*(backward?a0[1]:a0[2]),e=v[3]*(backward?a0[2]:a1[0]);
        a+=v[4]*(backward?a1[0]:a1[1]); b+=v[5]*(backward?a1[1]:a1[2]); d+=v[6]*(backward?a1[2]:a2[0]); e+=v[7]*(backward?a2[0]:a2[1]);
        a+=v[8]*(backward?a2[1]:a2[2]); b+=v[9]*(backward?a2[2]:a3[0]); d+=v[10]*(backward?a3[0]:a3[1]); e+=v[11]*(backward?a3[1]:a3[2]);
        const double sum=((a+b)+(d+e))+v[backward?0:12]*last;
        last=body(i,sum);
      }
    }
  }
  template<int W,class F> inline void visit(const double *x,F body)const{
    I i=0;
    for(const I &end:ends){
      warm(&end);
      if(end>0){
        I k=ptr[i];
        const I first=i;
        const J *z=col.data()+k;
        for(;i<end;++i,k+=W){
          if(W==13)valuesAhead(size_t(k)+208);
          else widePrefetch(size_t(k)+240);
          if(W==13){
            const double *v=val.data()+k;
            I dX=i-first;
            const double *a0=x+z[0]+dX,*a1=x+z[3]+dX,*a2=x+z[6]+dX,*a3=x+z[9]+dX;
            double a=v[0]*a0[0],b=v[1]*a0[1],d=v[2]*a0[2],e=v[3]*a1[0];
            a+=v[4]*a1[1];b+=v[5]*a1[2];d+=v[6]*a2[0];e+=v[7]*a2[1];
            a+=v[8]*a2[2];b+=v[9]*a3[0];d+=v[10]*a3[1];e+=v[11]*a3[2];
            body(i,((a+b)+(d+e))+v[12]*x[z[12]+dX]);
          }else body(i,product(k,W,x));
        }
      }else{
        for(;i< -end;++i){
          if(W==13)stream(i);else longer(i);
          body(i,dot(i,x));
        }
      }
    }
  }
  // Verify each absolute column before using a cross-row contiguous load.
  // Keep all column IDs in row-major CSR; only values change storage order.
  // Full, uncompressed CSR indices are checked for every simultaneous row.
  // The nonzero count is taken from the data. Values are laid out by lane
  // only after every column of all participating rows passes the test.
  static constexpr I B=4;
  void panels(){
    const I n=I(ptr.size())-1;
    I i=0;
    while(i<n){
      const I k=ptr[i],w=ptr[i+1]-k;
      bool ok=n-i>=B && w>=B && w<=32;
      for(I h=1;ok&&h<B;++h)ok=ptr[i+h+1]-ptr[i+h]==w;
      if(ok){
        const J *z=col.data()+k;
        for(I h=1;h<B;++h)for(I t=0;t<w;++t)ok&=z[w*h+t]-z[t]==h;
      }
      if(ok){
        double v[B*32];
        for(I t=0;t<w;++t)for(I h=0;h<B;++h)v[t*B+h]=val[k+w*h+t];
        __builtin_memcpy(val.data()+k,v,sizeof(double)*B*w);
        i+=B;
      }else ++i;
      const I last=ok?i:-i;
      if(!ends.empty()&&((ends.back()>0)==ok))ends.back()=last;
      else ends.push_back(last);
    }
  }
  template<class F> inline void sweepPanels(const double *x,F body)const{
    typedef double V __attribute__((vector_size(32)));
    I i=0;
    for(I end:ends){
      if(end<0){
        for(;i< -end;++i){longer(i);body(i,dot(i,x));}
        continue;
      }
      for(;i<end;i+=B){
        const I k=ptr[i],w=ptr[i+1]-k;
        const size_t ahead=size_t(k)+208;
        if(ahead+26*B<=val.size()){
          for(I h=0;h<26*B;h+=8)__builtin_prefetch(val.data()+ahead+h,0,0);
          __builtin_prefetch(col.data()+ahead,0,0);
          __builtin_prefetch(col.data()+ahead+16,0,0);
        }
        const J *c=col.data()+k;
        const double *v=val.data()+k;
        auto product4=[&](I t){
          V a,z;
          __builtin_memcpy(&a,v+t*B,sizeof a);
          __builtin_memcpy(&z,x+c[t],sizeof z);
          return a*z;
        };
        V a={},b={},d={},e={},s={};
        if(w==26){
          #pragma unroll
          for(I t=0;t<24;t+=4){
            a+=product4(t);b+=product4(t+1);
            d+=product4(t+2);e+=product4(t+3);
          }
          s=((a+b)+(d+e))+(product4(24)+product4(25));
        }else{
          // Less common cardinalities follow the original scalar order.
          for(I t=0;t<w;++t)s+=product4(t);
        }
        for(int j=0;j<B;++j)body(i+j,s[j]);
      }
    }
  }
};
struct Pack {
  virtual ~Pack(){}
  virtual void mv(const double *,double *,bool)=0;
  virtual int prolong(const SparseMatrix &, Vector &)=0;
  virtual void add_remote(const double *,double *)=0;
  virtual void gs(const double *,double *,bool,double *partial=nullptr)=0;
  virtual size_t bytes()const=0;
};
template<class J> struct Matrix final:Pack {
  const I n;
  Rows<J> lower,upper,off;
  Rows<I> halo;
  std::vector<double> diag,q;
  std::vector<I> boundary;
  // U restricted to columns actually changed by the injection operator.
  Rows<I> projected;
  std::vector<double> delta;
  bool recorded=false,ready=false;
  Matrix(SparseMatrix &A):n(A.localNumberOfRows),diag(n),q(n){
    const I cap=A.localNumberOfNonzeros/2;
    off.ptr.reserve(n+1); off.val.reserve(A.localNumberOfNonzeros); off.col.reserve(A.localNumberOfNonzeros);
    lower.val.reserve(cap); lower.col.reserve(cap);
    upper.val.reserve(cap); upper.col.reserve(cap);
    lower.ptr.reserve(n+1); upper.ptr.reserve(n+1); halo.ptr.reserve(n+1);
    for(I i=0;i<n;++i){
      lower.start();halo.start();off.start();
      for(int j=0;j<A.nonzerosInRow[i];++j){
        I c=A.mtxIndL[i][j];
        double v=A.matrixValues[i][j];
        if(c<n && c!=i)off.add(c,v);
        if(c>=n)halo.add(c,v);
        else if(c<i)lower.add(c,v);
        else if(c==i)diag[i]=v;
      }
      if(halo.ptr.back()!=I(halo.val.size()))boundary.push_back(i);
      // Keep ReplaceMatrixDiagonal and both optimized kernels in sync.
      A.matrixDiagonal[i]=&diag[i];
    }
    lower.start();halo.start();off.start();
    std::vector<I> affected;
    if(A.mgData && A.mgData->numberOfPresmootherSteps>0 &&
       A.mgData->numberOfPostsmootherSteps>0){
      I count=A.mgData->rc->localLength;
      affected.assign(n,-1);
      delta.resize(count);
      for(I k=0;k<count;++k)affected[A.mgData->f2cOperator[k]]=k;
      projected.ptr.reserve(n+1);
    }
    // Store the upper triangle in the order of the backward solve.
    for(I i=n;i-- >0;){
      upper.start();
      for(int j=0;j<A.nonzerosInRow[i];++j){
        I c=A.mtxIndL[i][j];
        if(c>i && c<n)upper.add(c,A.matrixValues[i][j]);
      }
    }
    upper.start();
    lower.runs(13,1);upper.runs(13,-1);off.panels();
    if(!affected.empty()){
      for(I i=0;i<n;++i){
        projected.start();
        for(I k=upper.ptr[n-1-i];k<upper.ptr[n-i];++k){
          I c=affected[upper.col[k]];
          if(c>=0)projected.add(c,upper.val[k]);
        }
      }
      projected.start();
    }
  }
  int prolong(const SparseMatrix &a,Vector &x) override{
    if(!recorded)return ComputeProlongation_ref(a,x);
    // Exactly one injection per coarse entry. Keep the rounded difference.
    const auto *f=a.mgData->f2cOperator;
    const double *c=a.mgData->xc->values;
    for(I k=0;k<I(delta.size());++k){
      if(size_t(k)+64<delta.size() && (k&3)==0){
        __builtin_prefetch(f+k+64,0,3);
        __builtin_prefetch(c+k+64,0,3);
        __builtin_prefetch(delta.data()+k+64,1,3);
        __builtin_prefetch(x.values+f[k+64],1,3);
      }
      const I j=f[k];
      const double before=x.values[j];
      const double after=before+c[k];
      x.values[j]=after;
      delta[k]=after-before;
    }
    ready=true;
    return 0;
  }
  size_t bytes()const override{
    return sizeof(*this)+off.bytes()+projected.bytes()+8*delta.capacity()+boundary.capacity()*sizeof(I)+lower.bytes()+upper.bytes()+halo.bytes()+8*(diag.capacity()+q.capacity());
  }
  inline double remote(I i,const double *x)const{
    if(halo.ptr[i]==halo.ptr[i+1])return 0.;
    return halo.dot(i,x);
  }
  void mv(const double *x,double *y,bool partial) override{
    if(partial && recorded){
      // q holds the final U*x. Form each complete local product only once.
      constexpr I B=128;
      alignas(64) double tile[B];
      auto emit=[&](I first,I count){
        for(I j=0;j<count;++j){
          I row=first+j;
          y[row]=(q[row]+diag[row]*x[row])+tile[j];
        }
      };
      lower.template visit<13>(x,[&](I i,double sum){
        if((i&7)==0 && n-i>48){
          __builtin_prefetch(y+i+48,1,3);
          __builtin_prefetch(x+i+48,0,3);
          __builtin_prefetch(q.data()+i+48,0,3);
          __builtin_prefetch(diag.data()+i+48,0,3);
        }
        tile[i%B]=sum;
        if(i%B==B-1)emit(i+1-B,B);
      });
      if(n%B)emit(n-n%B,n%B);
    }else if(partial){
      lower.template visit<13>(x,[&](I i,double sum){
        if((i&7)==0 && n-i>48){
          __builtin_prefetch(y+i+48,1,3);
          __builtin_prefetch(x+i+48,0,3);
        }
        y[i]+=sum;
      });
    }else{
      off.sweepPanels(x,[&](I i,double sum){
        if((i&7)==0 && n-i>32){
          __builtin_prefetch(y+i+32,1,3);
          __builtin_prefetch(x+i+32,0,3);
          __builtin_prefetch(diag.data()+i+32,0,3);
          __builtin_prefetch(off.ptr.data()+i+32,0,3);
        }
        y[i]=sum+diag[i]*x[i];
      });
    }
  }
  void add_remote(const double *x,double *y) override{
    for(size_t j=0;j<boundary.size();++j){
      if(j+32<boundary.size()){
        I row=boundary[j+32];
        __builtin_prefetch(y+row,1,3);
        __builtin_prefetch(halo.ptr.data()+row,0,3);
      }
      I i=boundary[j];
      halo.stream(i);
      y[i]+=halo.dot(i,x);
    }
  }
  // A fresh FP64 divide can start before the previous row is available.
  // Read the live diagonal for every row, including after TestCG changes it.
  static inline double quotient(double rhs,double d){
    const double a=__builtin_fabs(d);
    if(__builtin_expect(!(a>=1.e-300 && a<=1.e300),0))return rhs/d;
    return rhs*(1.0/d);
  }
  template<bool zero,bool reuse=false> void sweep(const double *r,double *x,double *partial){
    // q retains the forward lower product and the frozen off-rank contribution.
    lower.template solve<false>(x,[&](I i,double sum){
      // One cache line per eight FP64 entries, following the sweep.
      if((i&7)==0 && n-i>40){
        __builtin_prefetch(r+i+40,0,3);
        __builtin_prefetch(diag.data()+i+40,0,3);
        __builtin_prefetch(x+i+40,1,3);
        __builtin_prefetch(q.data()+i+40,1,3);
        if(!zero)__builtin_prefetch(halo.ptr.data()+i+40,0,3);
        if(reuse){
          __builtin_prefetch(projected.ptr.data()+i+40,0,3);
          const size_t k=size_t(projected.ptr[i])+48;
          if(k+8<projected.val.size()){
            __builtin_prefetch(projected.val.data()+k,0,3);
            __builtin_prefetch(projected.val.data()+k+8,0,3);
            __builtin_prefetch(projected.col.data()+k,0,3);
          }
        }
      }
      double base=r[i]-(zero?0.:remote(i,x));
      double u=zero?0.:(reuse?q[i]+projected.dot(i,delta.data()):upper.dot(n-1-i,x));
      q[i]=base-sum;
      x[i]=quotient(q[i]-u,diag[i]);
      return x[i];
    });
    ready=false;
    recorded=partial && !projected.ptr.empty();
    // At this point all strict upper local inputs are already final.
    // Reuse their full row product for the next complete A*x.
    upper.template solve<true>(x,[&](I rev,double u){
      I i=n-1-rev;
      if((i&7)==0 && i>=40){
        __builtin_prefetch(diag.data()+i-40,0,3);
        __builtin_prefetch(q.data()+i-40,0,3);
        __builtin_prefetch(x+i-40,1,3);
        if(partial&&!recorded)__builtin_prefetch(partial+i-40,1,3);
      }
      x[i]=quotient(q[i]-u,diag[i]);
      // The forward q dies here. Preserve U*x until the first postsweep.
      if(recorded)q[i]=u;
      else if(partial)partial[i]=u+diag[i]*x[i];
      return x[i];
    });
  }
  void gs(const double *r,double *x,bool zero,double *partial)override{
    if(zero)sweep<true>(r,x,partial);
    else if(ready)sweep<false,true>(r,x,partial);
    else sweep<false>(r,x,partial);
  }
};
std::vector<std::unique_ptr<Pack>> keep;
Pack& get(const SparseMatrix &a){return *static_cast<Pack*>(a.optimizationData);}
template<class Work> void overlap(const SparseMatrix &a,Vector &x,Work work){
#ifndef HPCG_NO_MPI
  const int n=a.numberOfSendNeighbors;
  std::vector<MPI_Request> req(2*n);
  double *out=a.sendBuffer,*in=x.values+a.localNumberOfRows;
  for(int i=0;i<n;++i){
    MPI_Irecv(in,a.receiveLength[i],MPI_DOUBLE,a.neighbors[i],99,MPI_COMM_WORLD,&req[i]);
    in+=a.receiveLength[i];
  }
  for(I k=0;k<a.totalToBeSent;++k){
    if(a.totalToBeSent-k>96){
      if((k&7)==0){
        __builtin_prefetch(a.elementsToSend+k+96,0,3);
        __builtin_prefetch(out+k+96,1,3);
      }
      __builtin_prefetch(x.values+a.elementsToSend[k+48],0,3);
    }
    out[k]=x.values[a.elementsToSend[k]];
  }
  for(int i=0;i<n;++i){
    MPI_Isend(out,a.sendLength[i],MPI_DOUBLE,a.neighbors[i],99,MPI_COMM_WORLD,&req[i+n]);
    out+=a.sendLength[i];
  }
#endif
  work();
#ifndef HPCG_NO_MPI
  if(n)MPI_Waitall(2*n,req.data(),MPI_STATUSES_IGNORE);
#endif
}
void syncX(const SparseMatrix &a,Vector &x){overlap(a,x,[](){});}
void fullProduct(const SparseMatrix &A,Vector &x,Vector &y,bool partial){
  auto &p=get(A);
  overlap(A,x,[&](){p.mv(x.values,y.values,partial);});
  p.add_remote(x.values,y.values);
}
}
static unsigned long long retained;
int OptimizeProblem(SparseMatrix &A,CGData &,Vector &,Vector &,Vector &){
  for(auto a=&A;a;a=a->Ac){
    Pack *p=new Matrix<I>(*a);
    keep.emplace_back(p);
    a->optimizationData=p;
  }
  retained=keep.capacity()*sizeof(keep[0]);
  for(const auto &p:keep)retained+=p->bytes();
#ifndef HPCG_NO_MPI
  MPI_Allreduce(MPI_IN_PLACE,&retained,1,MPI_UNSIGNED_LONG_LONG,MPI_SUM,MPI_COMM_WORLD);
#endif
  return 0;
}
double OptimizeProblemMemoryUse(const SparseMatrix &){return double(retained);}
int ComputeSPMV(const SparseMatrix &A,Vector &x,Vector &y){
  fullProduct(A,x,y,false);return 0;
}
int ComputeMG(const SparseMatrix &A,const Vector &r,Vector &x){
  auto &p=get(A);
  auto m=A.mgData;
  // First zero-start sweep reads strictly earlier lower entries only.
  // With no presweep the full product needs an actual zero vector.
  if(m && !m->numberOfPresmootherSteps)ZeroVector(x);
  else std::fill(x.values+A.localNumberOfRows,x.values+x.localLength,0.);
  for(int k=0;k<(m?m->numberOfPresmootherSteps:1);++k){
    if(k)syncX(A,x);
    p.gs(r.values,x.values,k==0,(m && k+1==m->numberOfPresmootherSteps)?m->Axf->values:nullptr);
  }
  if(!m)return 0;
  fullProduct(A,x,*m->Axf,m->numberOfPresmootherSteps>0);
  int err=0;
  if(!err)err=ComputeRestriction_ref(A,r);
  if(!err)err=ComputeMG(*A.Ac,*m->rc,*m->xc);
  if(!err)err=p.prolong(A,x);
  if(err)return err;
  for(int k=0;k<m->numberOfPostsmootherSteps;++k){
    syncX(A,x);
    p.gs(r.values,x.values,false);
  }
  return 0;
}

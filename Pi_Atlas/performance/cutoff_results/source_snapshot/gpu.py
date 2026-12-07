"""Optional CUDA double-precision kernels for slow independent sums/quadratures.
The benchmark admits this backend only after a local GPU validation pass.
No GPU was exposed on the development host. Kernel compilation is untimed;
synchronization, kernel execution, transfer and final reduction are timed.
"""
import math
from loops import K
CUDA=r'''
extern "C" __global__ void atlas_sum(int kind, long long N, double* output) {
  long long tid=(long long)blockIdx.x*blockDim.x+threadIdx.x;
  long long stride=(long long)gridDim.x*blockDim.x;
  long long M=(kind==6||kind==9||kind==10)?2*N:N;
  double s=0.0,c=0.0;
  for(long long j=tid;j<M;j+=stride){
    double n=(double)j+1.0,x,v;
    if(kind==0)v=(j%2?-1.0:1.0)/(2.0*j+1.0);
    else if(kind==1)v=(j%2?-4.0:4.0)/((2*n)*(2*n+1)*(2*n+2));
    else if(kind==2)v=1.0/(n*n);
    else if(kind==3)v=(j%2?-1.0:1.0)/(n*n);
    else if(kind==4)v=log1p(1.0/(4*n*n-1));
    else if(kind==6||kind==9||kind==10){
      if(j==0)continue;
      x=(double)j/M;
      if(kind==6)v=1.0/(1+x*x);
      else if(kind==9)v=x*x*x*x*(1-x)*(1-x)*(1-x)*(1-x)/(1+x*x);
      else v=log1p(x*x)/(x*x);
      v*=(j%2?4.0:2.0);
    }else if(kind==7){x=(j+0.5)/N;v=sqrt((1-x)*(1+x));}
    else {x=(j+0.5)/N;double u=x/(1-x);v=exp(-u*u)/((1-x)*(1-x));}
    double y=v-c,t=s+y;c=(t-s)-y;s=t;
  }
  output[tid]=s;
}
'''
cp=None;kernel=None;info=None
def initialize():
    global cp,kernel,info
    import cupy as module
    import numpy as np
    cp=module;props=cp.cuda.runtime.getDeviceProperties(0)
    kernel=cp.RawKernel(CUDA,'atlas_sum',options=('--std=c++11',))
    info={'name':props['name'].decode() if isinstance(props['name'],bytes) else props['name'],
          'multiprocessors':props['multiProcessorCount'],'blocks':props['multiProcessorCount']*4}
    for kind in ['leibniz','nilakantha','basel','eta','wallis','integral_atan','integral_circle','integral_gaussian','integral_dalzell','integral_log']:
        from loops import calculate as cpu
        a=calculate(kind,1024);b=cpu(kind,1024,1)
        if not math.isfinite(a) or abs(a-b)>2e-12:raise ArithmeticError('CUDA validation failed: '+kind)
    info.update(validation='ten finite sums agree with compiled CPU at N=1024 within 2e-12',
                cupy=cp.__version__, runtime=cp.cuda.runtime.runtimeGetVersion(),
                driver_api=cp.cuda.runtime.driverGetVersion(), vram_bytes=props['totalGlobalMem'])
    return info

def calculate(kind,N):
    import numpy as np
    blocks=info['blocks'];threads=256
    cp.cuda.Stream.null.synchronize()
    output=cp.empty(blocks*threads,dtype=cp.float64)
    kernel((blocks,),(threads,),(np.int32(K[kind]),np.int64(N),output))
    values=output.get();cp.cuda.Stream.null.synchronize();s=math.fsum(values)
    if kind=='leibniz':return 4*s
    if kind=='nilakantha':return 3+s
    if kind=='basel':return math.sqrt(6*s)
    if kind=='eta':return math.sqrt(12*s)
    if kind=='wallis':return 2*math.exp(s)
    if kind=='integral_atan':return 4*(s+1.5)/(6*N)
    if kind=='integral_circle':return 4*s/N
    if kind=='integral_gaussian':return 4*(s/N)**2
    if kind=='integral_dalzell':return 22/7-s/(6*N)
    return 2*(math.log(2)+(s+1+math.log(2))/(6*N))

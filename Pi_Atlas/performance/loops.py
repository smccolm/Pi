"""JIT-compiled independent blocks with compensated summation; no fastmath."""
import math
import numpy as np
from numba import njit,prange,set_num_threads

K={'leibniz':0,'nilakantha':1,'basel':2,'eta':3,'wallis':4,'brouncker':5,
   'integral_atan':6,'integral_circle':7,'integral_gaussian':8,
   'integral_dalzell':9,'integral_log':10}

@njit(cache=True,parallel=True)
def kernel(kind,N,blocks):
    out=np.zeros(blocks)
    M=2*N if kind in (6,9,10) else N
    for block in prange(blocks):
        lo=block*M//blocks;hi=(block+1)*M//blocks
        total=0.0;c=0.0
        for j in range(lo,hi):
            if kind==0:v=(1.0 if j%2==0 else -1.0)/(2*j+1)
            elif kind==1:
                n=float(j+1);v=(4.0 if j%2==0 else -4.0)/((2*n)*(2*n+1)*(2*n+2))
            elif kind==2:v=1.0/((float(j)+1)**2)
            elif kind==3:v=(1.0 if j%2==0 else -1.0)/((float(j)+1)**2)
            elif kind==4:
                n=float(j+1);v=math.log1p(1.0/(4*n*n-1))
            elif kind in (6,9,10):
                # Trapezoid endpoints are added outside the parallel sum.
                if j==0:continue
                x=j/M
                if kind==6:y=1/(1+x*x)
                elif kind==9:y=x**4*(1-x)**4/(1+x*x)
                else:y=math.log1p(x*x)/(x*x)
                v=(4 if j%2 else 2)*y
            elif kind==7:
                x=(j+0.5)/N;v=math.sqrt((1-x)*(1+x))
            else:
                x=(j+0.5)/N;v=math.exp(-(x/(1-x))**2)/(1-x)**2
            y=v-c;t=total+y;c=(t-total)-y;total=t
        out[block]=total
    s=0.0;c=0.0
    for x in out:
        y=x-c;t=s+y;c=(t-s)-y;s=t
    if kind==0:return 4*s
    if kind==1:return 3+s
    if kind==2:return math.sqrt(6*s)
    if kind==3:return math.sqrt(12*s)
    if kind==4:return 2*math.exp(s)
    if kind==6:return 4*(s+1.5)/(3*M)
    if kind==7:return 4*s/N
    if kind==8:return 4*(s/N)**2
    if kind==9:return 22/7-s/(3*M)
    return 2*(math.log(2)+(s+1+math.log(2))/(3*M))

@njit(cache=True)
def brouncker(N):
    t=0.0
    for j in range(N,0,-1):t=(2.0*j-1)**2/(2+t)
    return 4/(1+t)

def calculate(kind,N,workers):
    set_num_threads(max(1,workers))
    return brouncker(N) if kind=='brouncker' else kernel(K[kind],N,max(1,workers)*8)

def warm(workers):
    calculate('leibniz',16,workers);brouncker(16)

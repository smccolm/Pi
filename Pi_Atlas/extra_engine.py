"""Runtime evaluators for correction, factorial, convolution and nonic methods."""
import math

KINDS={'factorial_sum','madhava_correction','nonic','sato7','trinomial','sun_w','integral_dalzell','integral_log','atan_cf','asin_cf','rational_blocks'}

def evaluate(kind,ctx,N,p,tick,number):
    if kind=='rational_blocks':
        q=number(ctx,p['q']);power=ctx.mpf(1);total=ctx.mpf(0)
        for n in range(N):
            tick(n);total+=power*sum(ctx.mpf(c)/(a*n+b)**k for c,a,b,k in p['block']);power*=q
        return (number(ctx,p['scale'])*total)**number(ctx,p['power'])
    if kind in ['atan_cf','asin_cf']:
        tail=ctx.mpf(0)
        for j in range(N,0,-1):
            tick(j)
            if kind=='atan_cf':tail=ctx.mpf(j*j)/(2*j+1+tail)
            else:
                a=2*((j+1)//2);tail=ctx.mpf(a*(a-1))/(4*(2*j+1-tail))
        return 4/(1+tail) if kind=='atan_cf' else 3*ctx.sqrt(3)/(2*(1-tail))
    if kind=='factorial_sum':
        q=number(ctx,p['q']);poly=[number(ctx,c) for c in p['poly']]
        start=p['start'];t=q**start
        for a,b,power in p['factors']:t*=ctx.mpf(math.factorial(a*start+b))**power
        total=ctx.mpf(0)
        for n in range(start,start+N):
            tick(n-start);weight=ctx.mpf(0)
            for c in reversed(poly):weight=weight*n+c
            for a,b,power in p['den']:weight/=ctx.mpf(a*n+b)**power
            total+=t*weight
            t*=q
            for a,b,power in p['factors']:
                product=1
                for j in range(1,a+1):product*=a*n+b+j
                t*=ctx.mpf(product)**power
        result=number(ctx,p['offset'])+number(ctx,p['scale'])*total
        return result**number(ctx,p['power'])
    if kind=='madhava_correction':
        total=ctx.mpf(0)
        for n in range(N):tick(n);total+=ctx.mpf((-1)**n)/(2*n+1)
        tail=ctx.mpf(4*N)
        for j in range(p['order']-1,0,-1):tail=4*N+4*j*j/tail
        return 4*(total+(-1)**N/tail)
    if kind=='nonic':
        a=ctx.mpf(1)/3;r=(ctx.sqrt(3)-1)/2;s=ctx.root(1-r**3,3)
        for k in range(N):
            tick(k);t=1+2*r;u=ctx.root(9*r*(1+r+r*r),3);v=t*t+t*u+u*u;w=27*(1+s+s*s)/v
            a=w*a+ctx.mpf(3)**(2*k-1)*(1-w)
            s=(1-r)**3/((t+2*u)*v);r=ctx.root(1-s**3,3)
            if s==0:break
        return 1/a
    if kind in ['sato7','trinomial','sun_w']:
        total=ctx.mpf(0);power=ctx.mpf(1)
        if kind=='trinomial':
            tr=[1,1]
            for n in range(1,N):tick(n);tr.append(((2*n+1)*tr[-1]+99*n*tr[-2])//(n+1))
        for n in range(N):
            tick(n);coef=ctx.mpf(0) if kind=='sun_w' else 0
            xp=ctx.mpf(1)
            for j in range(n+1):
                tick(j)
                if kind=='sato7':coef+=math.comb(n,j)**2*math.comb(2*j,n)*math.comb(n+j,j)
                elif kind=='trinomial':coef+=math.comb(n,j)**2*tr[j]*tr[n-j]
                else:coef+=math.comb(n,j)*math.comb(n+j,j)*math.comb(2*j,j)*math.comb(2*(n-j),n-j)*xp;xp*=ctx.mpf(1444)/1445
            if kind=='sato7':total+=power*coef*(11895*n+1286);power/=-22**3
            elif kind=='trinomial':total+=power*coef*(3*n+1);power/=-100
            else:total+=power*coef*(41673840*n+4777111);power/=5780
        if kind=='sato7':return 22**3/(ctx.sqrt(7)*total)
        if kind=='trinomial':return 25/(8*total)
        return 147758475/(ctx.sqrt(95)*total)
    if kind in ['integral_dalzell','integral_log']:
        def f(x):
            if kind=='integral_dalzell':return x**4*(1-x)**4/(1+x*x)
            return ctx.log1p(x*x)/(x*x) if x else ctx.mpf(1)
        M=2*N;total=f(ctx.mpf(0))+f(ctx.mpf(1))
        for j in range(1,M):tick(j);total+=(4 if j%2 else 2)*f(ctx.mpf(j)/M)
        integral=total/(3*M)
        return ctx.mpf(22)/7-integral if kind=='integral_dalzell' else 2*(ctx.log(2)+integral)
    raise ValueError('Unknown additional evaluator')

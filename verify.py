"""Independent small numerical checks. None of the proofs use floating-point evidence."""
from cmath import exp
from math import pi, log, cos, sin

def check_coefficient(n, samples=2048):
    b = {1: 0.06 + 0.01j, 2: -0.032 + 0.004j,
         4: 0.008 + 0.009j, 7: 0.002 - 0.004j}
    P = {m+1: m*c for m,c in b.items()}
    # Coefficients of -log(1-P) from its logarithmic differential equation.
    d = [0j] * (n+1)
    for m in range(1,n+1):
        d[m] = P.get(m,0) + sum((m-s)*d[m-s]*p
                                for s,p in P.items() if s<m) / m
    mean = 0
    freq = 0j
    peak = -1
    for h in range(samples):
        t = exp(2j*pi*h / samples)
        nodes = [exp(2j*pi*k/n)/t for k in range(n)]
        z = [v + sum(c*v**(-m) for m,c in b.items()) for v in nodes]
        val = 2*sum(log(abs(z[k]-z[l])) for k in range(n) for l in range(k))
        val -= n*log(n)
        mean += val / samples
        freq += val * t**(-n) / samples
        peak = max(peak,val)
    error = abs(freq-n*d[n]/2)
    assert abs(mean)<2e-12 and error<2e-12 and peak+2e-10>=abs(n*d[n]/2)
    return error

def check_phase(n):
    theta = [2*pi*j/n for j in range(n)]
    u = [0.7*cos(t)+0.3*sin(2*t)-0.12*cos(4*t) for t in theta]
    z = [exp(1j*(t+a/n)) for t,a in zip(theta,u)]
    deficit = n*log(n)-2*sum(log(abs(z[k]-z[l])) for k in range(n) for l in range(k))
    approx = sum((u[k]-u[l])**2/abs(exp(1j*theta[k])-exp(1j*theta[l]))**2
                 for k in range(n) for l in range(k))/n**2
    exact_fourier = sum(m*(n-m)/n*a*a/4 for m,a in [(1,.7),(2,.3),(4,.12)])
    assert abs(approx-exact_fourier)<1e-12
    return deficit,approx


def check_exact():
    """Two independent Taylor recursions over rationals, through order 32."""
    from fractions import Fraction as Q
    N = 32
    b = {1:Q(1,25), 3:-Q(1,175), 6:Q(1,3000), 10:Q(3,800)}
    assert sum(k*abs(v) for k,v in b.items()) < 1
    # Bivariate quotient 1-A on the reciprocal bidisk.
    A = {(p,k+1-p):v for k,v in b.items() for p in range(1,k+1)}
    # (1-A) Euler(-log(1-A)) = Euler(A).
    tab = {}
    for m in range(2,N+1):
        for p in range(1,m):
            q = m-p
            tab[p,q] = A.get((p,q),Q(0)) + sum(
                Q(m-a-c, m)*v*tab[p-a,q-c]
                for (a,c),v in A.items() if a<p and c<q)
    # Sum powers of 1-g' with the ordinary logarithm weights.
    P = {k+1:k*v for k,v in b.items()}
    power = {0:Q(1)}
    d = [Q(0)]*(N+1)
    for r in range(1,N//2+1):
        nxt = {}
        for a,v in power.items():
            for k,w in P.items():
                if a+k<=N:
                    nxt[a+k] = nxt.get(a+k,Q(0))+v*w
        for a,v in nxt.items():
            d[a] += v/r
        power=nxt
    for m in range(2,N+1):
        for q in range(1,m):
            assert tab[m-q,q]==tab[q,m-q]
        for n in range(2,m+1):
            # The ordered-pair root sum is the product of the two
            # geometric sums minus the diagonal geometric sum.
            h = -sum(tab[p,m-p] * (n*n*(p%n==0 and (m-p)%n==0)-n*(m%n==0))
                     for p in range(1,m))
            if n==m:
                assert h==n*d[n]
            if m%n:
                assert h==0
    print("exact rational checks through order",N)


def check_packet(j,steps):
    """Section 8. Piecewise linear Fourier coefficients and log-scale quadrature.

    Integrate cos(u)-1 instead of cos(u) since V has zero mean.
    Only scales within 26 of a quadrature point are needed for this
    floating-point check. The proof does not use this truncation.
    """
    J,L=j**3,j**2
    c=[cos(2*pi*k/L) for k in range(J+1)]
    # The maximum is attained at a knot of the linear interpolation.
    mass=moment=peak=0
    for k in range(J,0,-1):
        peak=max(peak,abs(mass-moment)/J)
        mass+=c[k]
        moment=(moment+c[k])/2
    peak=max(peak,abs(mass-moment)/J,abs(mass)/J)
    integral=0
    for a in range(steps):
        v=(a+.5)/steps
        kernel={}
        for l in range(-26,27):
            z=2.**(l-v)
            kernel[l]=4*log(2)/pi*sin(z/2)**2/z
        for r in range(J):
            x=r+v
            half=2.**(-x-1) if x<60 else 0.
            corr=(half/sin(half))**2 if half else 1.
            test=cos((pi/2)*(1-cos(2*pi*x/L)))-1
            val=sum(kernel[l]*c[r+l]
                    for l in range(max(-26,1-r),min(26,J-r)+1))
            integral+=test*val*corr
    return peak,integral/(J*steps)


if __name__=="__main__":
    check_exact()
    print("largest coefficient error", max(check_coefficient(n) for n in range(2,15)))
    for n in [32,64,128,256,512]:
        deficit,quad = check_phase(n)
        print("n = %d, circle deficit %.10f, quadratic form %.10f" % (n,deficit,quad))
    limit = (.7**2 + 2*.3**2 + 4*.12**2)/4
    print("predicted phase limit %.10f" % limit)
    assert abs(deficit-limit)<0.001


    print("j    maximum Fourier coefficient    phase pairing     mesh difference")
    for j in [2,4,8,16]:
        peak,pair=check_packet(j,48)
        _,coarse=check_packet(j,24)
        print("%2d   %.10f                   %.10f      %.3g" %
              (j,peak,pair,abs(pair-coarse)))
        assert abs(pair-coarse)<.005 and peak<.5/j
    assert pair>.5

"""A324155. Run python verify_analytic_and_small_bases.py (no nonstandard modules).
Analytic inequalities and small-base certificates use exact rational intervals.
For 21 <= b < B run the companion verify_finite_bases_mpfr.cpp separately. The three selected
MPFR witnesses below are rechecked using integer fixed-point powering.
"""
from fractions import Fraction as Q
from functools import lru_cache
from math import isqrt
if not __debug__:
    raise RuntimeError("assertions must be enabled")
B = 18_000_000
S = 1 << 192
K = 72
assert 9*S < 4*3**(2*K+1)  # scaled atanh tail <= (9/4)*S/3^(2K+1) < 1

@lru_cache(None)
def small(n,d):
    assert d <= n <= 2*d
    x,y = n-d,n+d
    # 2 atanh(x/y), floor each summand, at most K lost units + 1 tail.
    a = sum(2*S*x**j//(j*y**j) for j in range(1,2*K,2))
    return Q(a,S),Q(a+K+1,S)

@lru_cache(None)
def ln(v):
    v = Q(v)
    if v < 1:
        assert v > 0
        a,b = ln(1/v)
        return -b,-a
    n,d = v.numerator,v.denominator
    e = (n//d).bit_length()-1
    a,b = small(n,d<<e)
    c,f = small(2,1)
    return a+e*c, b+e*f

def lo(x): return ln(x)[0]
def hi(x): return ln(x)[1]
def show(label,x):
    # Round the printed certificate outwards too. All printed bounds are positive.
    scale=10**12
    n=-((-x*scale)//1) if '<' in label else (x*scale)//1
    print(label, str(n//scale)+'.'+str(n%scale).zfill(12))

def analytic():
    b=B
    L=320*b
    a=Q(35,1000)
    f=Q(34,1000)
    c=1-f
    D=Q(b-1,b)
    U=a*L
    g=1-3*a
    R=Q('55.241')
    M=Q('2.045')
    C=2033
    assert (L,U,C)==(5760000000,201600000,2033)
    print('b >=',b,'L >=',L,'U >=',U,'C =',C)
    # u=b^(20b) is admissible, L >= log u >= 320b.
    assert lo(b)>16 and 20/D<21 and L>hi(60184)
    assert lo(L-Q('1.1'))>21
    show('log B >',lo(b))
    show('log(L0 - 1.1) >',lo(L-Q('1.1')))
    # D^2 log b > 2. For t=cL, log(c D^3 L^f / 2)>0.
    assert D**2*lo(b)>16 and 0<c<1 and c*20*b>1
    bt=lo(c*D**3/2)+f*lo(L)
    assert bt>Q('0.03638')
    show('BT lower endpoint D^2 log B >=',D**2*lo(b))
    show('log(BT upper endpoint bound / 2) >=',bt)
    # Sum Re(1/rho) < 1/20 from pi>3 and Euler gamma < H_200-log 200.
    H=sum(Q(1,i) for i in range(1,201))
    assert H-lo(200)<Q('.58') and lo(12)>Q('2.48')
    assert 1+(H-lo(200)-lo(12))/2 < Q(1,20)
    assert Q(1,2)/(1+3**2)==Q(1,20) and Q(2,20)*2<1
    # CHJ, Thm 1.2, Table 4, log x_M = 1000, alpha=1/10.
    # y=A or X <= 2A. T=e^(aL)>2L, 4T<A^(.1) implies 2T+2<y^(.1).
    assert L>1000 and L>hi(2) and 2*L>2000>51
    assert U>hi(2*L) and a*L>1 and (Q(1,10)-a)*L>hi(4)
    assert 0<f<a and 5*M<11
    # Truncation: 11 L exp(-(a-f)L) < 1/(4L). Derivative in log L.
    trunc=(a-f)*L-hi(44*L**2)
    assert trunc>5759951 and (a-f)*L>2
    show('truncation log surplus >=',trunc)
    # Low-zero bound T^2 exp(-L/10) < 1/(4L).
    r=Q(1,10)-2*a
    low=r*L-hi(4*L)
    assert low>172799976 and r*L>1
    show('low-zero log surplus >=',low)
    # Fiori, Kadiri and Swidinsky, Corollary 2.9, Table 8 (a1=.77).
    # Closed hundredths from .90 through 1.00. Only the two tilde columns.
    c1 = list(map(Q, '12.5220 13.0287 13.5468 14.0757 14.6145 15.1623 15.7181 16.2805 16.8481 17.4194'.split()))
    c2 = list(map(Q, '2.8915 2.8112 2.7309 2.6506 2.5702 2.4897 2.4093 2.3287 2.2481 2.1675'.split()))
    assert len(c1)==len(c2)==10 and max(c1)<18 and max(c2)<3
    assert U>hi(3*10**12) and lo(U)>19 and g>0
    assert U/3-2*hi(U)>67199961 and Q(2,U)<Q(1,3)
    assert 2*(18+3)<C
    show('U/3 - 2 log U >=',U/3-2*hi(U))
    # Chourasiya and Simonic, Corollary 1, Table 1 (last four intervals).
    rows = [tuple(map(Q, row.split())) for row in (
        '24.83 5.745 101.9', '29.01 5.463 96.87',
        '35.35 5.180 91.86', '46.06 4.897 86.84')]
    maxima = tuple(map(max, zip(*rows)))
    assert maxima == (Q('46.06'), Q('5.745'), Q('101.9'))
    assert Q(28,32)<=Q('0.90') and 2*sum(maxima)<C
    print('both public density estimates OK at C =',C)
    # MTY Thm 1.1 nu=1/(R*U^(2/3)*log(U)^(1/3)). nu < 1/10.
    assert R**3*U**2*lo(U)>1000
    # E=g*nu*L and required E > log(4 C U^3 L/g). Compare cubes.
    E3=g**3*L/(R**3*a**2*hi(U))
    req=hi(4*C*U**3*L/g)
    assert E3>1045784>101**3 and req<Q('88.955')<89
    # dE/d(log L)=(1-1/log U)*E/3 > 4 for the entire ray.
    assert (1-1/lo(U))*101/3>31
    show('E^3 >=',E3)
    show('required log <=',req)
    show('dE/dlog L >=',(1-1/lo(U))*101/3)
    assert Q(3,4)<1
    print('analytic bound OK: E > 101 vs requirement < 89 at cutoff, increasing surplus')

co=list(map(Q,['1','1','2','6.024334','24.024334','120.12167','720.73002','6098']))
def G(t):
    assert t>=6000 and t-1>5393 and lo(t)>3
    return (t-1)/(hi(t)-1)
def upper(t):
    assert t>1
    return t*sum(v/lo(t)**i for i,v in enumerate(co,1))
def propagate(b,d):
    p=b**d
    q=b-1
    target=Q(q**(d+1),q-1) if b>2 else d
    ratio=q if b>2 else Q(d+1,d)
    assert G(p)>target
    assert b*(d*lo(b)-1)>ratio*((d+1)*hi(b)-1)
    assert b>ratio

def finite_small():
    for b,d in [(2,13),(3,8)]:
        z=pi=last=0
        for n in range(1,b**d):
            v=n
            while v and v%b: v//=b
            z+=int(v==0)
            pi+=int(n>=2 and all(n%k for k in range(2,isqrt(n)+1)))
            if pi<=z: last=n
        m,k,j={2:(2,1,0),3:(5,2,12)}[b]
        assert 1<m and 0<k<b and last==k*b**m+j
        assert 0<=j<b**(m-1)<=(b**m-1)//(b-1)
        propagate(b,d)
        print('b',b,'last',last,'tail starts at t =',b**d)
    data=[(10,1),(15,1),(20,4),(26,2),(32,2),(38,2),(45,1),(51,1),(58,1),
          (64,4),(71,2),(78,2),(85,3),(92,5),(100,1),(107,1),(114,4)]
    assert len(data)==17
    for b,(m,k) in enumerate(data,4):
        q=b-1
        p=b**m
        t=k*p
        z=k*q**m+(q**m-q)//(b-2)
        assert 0<k<b and m>=2 and p//b<=(p-1)//q
        assert upper(t)<z<G(t+p//b) and G(t+p)>z+q**m
        propagate(b,m+1)
    print('b=4..20 all four inequalities and propagation OK')
    assert 21**42>2**168 and Q(20,19)/2**168< Q(1,2**110)
    assert lo(21)>3 and 42*lo(21)>100
    assert sum(v/100**(i-2) for i,v in enumerate(co) if i>=2)<3
    print('MPFR common bounds OK: P>2^168, q/((b-2)*P)<2^-110, Axler cubic coefficient < 3')

def power(d,b,m):
    # scaled lower and upper endpoint integers, exponentiation by squaring
    x,y=d*S//b,d*S//b+1
    u=v=S
    while m:
        if m&1:
            u,v=u*x//S,v*y//S+1
        x,y=x*x//S,y*y//S+1
        m>>=1
    return Q(u,S),Q(v,S)
def independent(b,m,k):
    assert b>=21 and m>=2*b and 1<=k<b
    a,w=power(b-1,b,m)
    c=Q(1,b-2)
    eps=Q(1,2**110)
    x=m*lo(b)+lo(k)
    y=m*hi(b)+hi(k)
    z=(k+c)*w
    margins=[((k+c)*a-eps)*x-k*(1+1/x+3/x**2),
             k+Q(1,b)-eps-z*(y+Q(1,b*k)-1),
             k+1-eps-(z+w)*(m*hi(b)+hi(k+1)-1),
             b-eps-(b+c)*w*((m+1)*hi(b)-1)]
    assert min(margins)>0
    assert b*((m+1)*lo(b)-1)>(b-1)*((m+2)*hi(b)-1)
    print('independent b,m,k',b,m,k,'margins',*[format(float(e),'.11g') for e in margins])

if __name__=='__main__':
    analytic()
    finite_small()
    for case in ((7121455,153897878,27),(12831674,285707103,27),(14284541,319758014,23)):
        independent(*case)
    print('PASS; see verify_finite_bases_mpfr.cpp and mpfr_exhaustive.log for exhaustive b=21..17999999')



"""A triangular-lattice certificate for the planar disk.
Pure Python 3.10+, integer enumeration and exact fractions. Run without -O.
Vectors (a,b) represent a*(1,0)+b*(1/2,sqrt(3)/2).
Each row has its scale range [s,t], seven vertex weights, and a claimed bound.
"""
from fractions import Fraction as F
from itertools import product

RADII2 = (1,3,4,7,9,12,13)
ROWS = (
    ( 0, 1,( 7, 8, 6, 1, 1, 6, 0), 38),
    ( 2, 3,( 7, 1, 3, 2, 2, 5, 2), 37),
    ( 3, 4,(10,32, 8,16,10,42,24),264),
    ( 4, 5,(12,30,24,23,22,41,38),372),
    ( 5, 7,(11,16,19, 8, 8, 0, 0),102),
    ( 7, 8,(11, 7,14, 6, 0, 0, 0), 60),
    ( 8, 9,(10, 6,14, 6, 0, 0, 0), 58),
    (15,16,( 4, 1, 2, 0, 0, 0, 0), 10),
)
N=65
TARGET=36

def length2(p):
    a,b=p
    return a*a+a*b+b*b

def canonical(p):
    a,b=p
    return (a,b) if a>0 or (a==0 and b>0) else (-a,-b)

def main():
    if not __debug__:
        raise SystemExit("Run without -O to enable assertions.")
    # 4*length2 >= 3*max(a*a,b*b), so no coordinate of magnitude 5 occurs.
    P=sorted({canonical(p) for p in product(range(-4,5),repeat=2) if 0<length2(p)<=13},
             key=lambda p:(length2(p),p))
    radial=[length2(p) for p in P]
    mult=[radial.count(d) for d in RADII2]
    assert len(P)==27 and mult==[3,3,3,6,3,3,6]
    # A forbidden configuration is recorded on its last vertex. Repeated
    # summands (e.g., 2x=z) are automatically included by the double loop.
    where={p:i for i,p in enumerate(P)}
    conflicts=set()
    for i,(a,b) in enumerate(P):
        for j,(c,d) in enumerate(P):
            for sign in (-1,1):
                z=canonical((a+sign*c,b+sign*d))
                if z in where:
                    conflicts.add((1<<i)|(1<<j)|(1<<where[z]))
    assert len(conflicts)==138
    banned=[[] for _ in P]
    for mask in conflicts:
        i=mask.bit_length()-1
        banned[i].append(mask^(1<<i))
    # Enumerate every feasible selection once by its increasing list of bits.
    weights=[tuple(w[RADII2.index(d)] for _,_,w,_ in ROWS) for d in radial]
    maxima=[0]*len(ROWS)
    count=0
    def visit(start,selected,scores):
        nonlocal count
        count+=1
        for j,v in enumerate(scores):
            if v>maxima[j]:maxima[j]=v
        for i in range(start,len(P)):
            if any((selected&b)==b for b in banned[i]):continue
            visit(i+1,selected|(1<<i),tuple(x+y for x,y in zip(scores,weights[i])))
    visit(0,0,(0,)*len(ROWS))
    expected=[b for _,_,_,b in ROWS]
    assert maxima==expected,(maxima,expected)
    print("27 antipodal pairs. 138 forbidden selections.",count,"admissible subsets.")
    print("Eight weighted maxima:",maxima)
    # C_j is the coefficient of the mean density in [(j-1)/65,j/65].
    coeff=[F(0)]*N
    cost=0
    for s,t,w,b in ROWS:
        cost+=(t-s)*b
        for i,n,q in zip(RADII2,mult,w):
            if not q: continue
            assert 0<=s<t and t*i<=N
            for j in range(s*i,t*i):
                coeff[j]+=F(n*q,i)
    shortfall=sum(max(0,TARGET-x) for x in coeff)
    upper=(cost+F(2,3)*shortfall)/(N*TARGET)
    print("Integrated cost:",cost,". Coefficient shortfall:",shortfall)
    print("Disk upper bound:",upper,"=",float(upper))
    assert upper<F(249,500)
    print("All integer and fraction checks passed.")

if __name__=='__main__':
    main()

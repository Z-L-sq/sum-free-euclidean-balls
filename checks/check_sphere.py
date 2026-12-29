"""Exact arithmetic certificates for the spherical part of the research note.
Python 3.10+ standard library only. No independence assumption on triangles.
Checks the geometry, both parity arguments, the S^3 angle comparison,
the S^4 coefficient bound through degree 510, and the tail constants.
Analytical ingredients (invariance, harmonic expansion and integration over
the sphere) are proved or referenced in the note, not asserted by this code.
"""
from fractions import Fraction as F
from itertools import product
from itertools import islice

def dot(a,b):
    # Basis scaled by (1, sqrt(3), sqrt(3), sqrt(393)).
    return sum(x*y*w for x,y,w in zip(a,b,(1,3,3,393)))

def add(a,b):
    return tuple(x+y for x,y in zip(a,b))

def sub(a,b):
    return tuple(x-y for x,y in zip(a,b))

def gadget():
    v = (1,0,0,0)
    a,b,c,d = [(F(i,4),F(j,4),F(1,2),0)
               for i,j in [(1,1),(-1,1),(1,-1),(-1,-1)]]
    e,g = [(F(i,4),0,F(7,24),F(1,24)) for i in (1,-1)]
    x,y,z,w = sub(a,d), sub(c,b), sub(a,e), sub(c,e)
    assert sub(b,g) == z and sub(d,g) == w and add(x,y) == v
    lines = [v,x,y,a,b,c,d,e,g,z,w]
    assert all(dot(P,P)==1 for P in lines)
    assert all(abs(dot(P,Q)) < 1 for i,P in enumerate(lines) for Q in lines[:i])
    groups = [(0,1,2),(1,3,6),(2,5,4),(9,3,7),(9,4,8),(10,5,7),(10,6,8)]
    for i,j,k in groups:
        assert lines[i] in (add(lines[j],lines[k]),sub(lines[j],lines[k]))
    for i in range(11):
        assert sum(i in edge for edge in groups) == (1 if i==0 else 2)
    # v projects parallel to a vertex in groups 2 and 3, perpendicular
    # to a vertex in groups 4 to 7, with squared norms 1/4 and 1/12.
    for idx,edge in enumerate(groups[1:]):
        i,j,k = edge
        inner = [abs(dot(v,lines[m])) for m in edge]
        assert inner == [F(1,2) if idx<2 else 0, F(1,4), F(1,4)]
        a1,b1 = dot(v,lines[i]),dot(v,lines[j])
        d1 = dot(lines[i],lines[j])
        proj = (a1*a1-2*d1*a1*b1+b1*b1)/(1-d1*d1)
        assert proj == (F(1,4) if idx<2 else F(1,12))
    valid=0
    for mask in product([0,1], repeat=11):
        ns=[sum(mask[i] for i in edge) for edge in groups]
        if max(ns)>2:
            continue
        valid+=1
        assert sum(n==1 for n in ns)%2==mask[0]
        assert int(mask[1]!=mask[2])<=sum(n==1 for n in ns[1:])
    print("7 groups verified. Admissible 0/1 assignments:",valid)


def angle_geometry():
    # u_+(a) = v/4 + sqrt(15) a/4, and u_-(a) has -v/4.
    # Only squared lengths and projection inner products are needed.
    assert F(1,16)+F(15,16)==1
    assert F(1,4)+2*F(15,16)*(1-F(3,5))==1
    assert 2*F(15,16)*(1-F(7,15))==1
    triples1=[(0,1,2),(1,3,6),(2,5,4)]  # V,X,Y,a+,a-,b+,b-
    triples2=[(0,1,3),(0,2,4)]           # Z,a+,a-,c+,c-
    for mask in product([0,1],repeat=7):
        N=[sum(mask[i] for i in e) for e in triples1]
        if max(N)>2:continue
        change=(sum(mask[3:])%2)
        assert mask[0] <= mask[0]*(N.count(1)+change)
    for mask in product([0,1],repeat=5):
        N=[sum(mask[i] for i in e) for e in triples2]
        if max(N)>2:continue
        assert sum(mask[1:])%2 <= N.count(1)
    print("Two angular configurations and parity inequalities verified.")

def normalized(t,n):
    """P_j in dimension n, in increasing degree starting at zero."""
    a,b=F(1),t
    yield a
    yield b
    j=2
    while True:
        a,b=b, ((2*j+n-4)*t*b-(j-1)*a)/(j+n-3)
        yield b
        j+=1

R=F(23,20)
u=F(1,8)
delta=F(1,8)
t1,t2=F(19,20),F(99,100)
w1,w2=F(59,200),F(9,100)
goal=F(481,1000)

def angle_comparison():
    rows=[]
    pairs=zip(normalized(F(3,5),4),normalized(F(7,15),4))
    for j,(a,b) in enumerate(islice(pairs,18)):
        if j==0 or j%2:continue
        assert b<1 and 1-a<R*(1-b)
        rows.append(((1-a)/(1-b),j))
    assert len(rows)==8
    assert 1-F(3,5)**2>=F(16,25) and 1-F(7,15)**2>=F(16,25)
    c=F(5,4*19)
    assert 1+c<R*(1-c)  # Applies at all degrees >=18.
    print("S^3 comparison holds. Largest tested ratio at j =",max(rows)[1],
          "(%.9f)."%float(max(rows)[0]))

def average(A,B2):
    """E P_j^5(A+B Z), with Z uniform on [-1,1], by Legendre integration.

    Evaluate P_{j+1}^3(A+B) as c+d B using the rule B^2=B2.
    Substituting -B gives c-d B, so the average is 2d/((j+1)(j+2)).
    This is a formal polynomial reduction even if B2 is a rational square.
    """
    a,b,c,d=F(1),F(0),A,F(1)
    yield d
    j=1
    while True:
        a,b,c,d=c,d,((2*j+1)*(A*c+B2*d)-j*a)/(j+1),((2*j+1)*(A*d+c)-j*b)/(j+1)
        yield 2*d/((j+1)*(j+2))
        j+=1

def coefficients():
    pairs=[(F(1,4),F(9,16)),(F(1,8),F(9,16)),
           (F(1,12),F(121,144)),(F(1,24),F(121,144)),
           (F(0),F(11,16)),(F(1,8),F(11,16))]
    tests=[F(0),F(1,4),F(1,2),t1,2*t1*t1-1,t2,2*t2*t2-1]
    streams=[average(A,B2) for A,B2 in pairs]+[normalized(t,5) for t in tests]
    for A,B2 in pairs:
        assert B2>=F(9,16) and (1-A)**2>=B2 and 0<=A<=1
    for j,(a,b,c,d,e,f,z,g,h,x1,y1,x2,y2) in enumerate(zip(*streams)):
        if j==0 or j%2:continue
        v=(a+2*b+R*R*(c+2*d)+2*R*(e+2*f))/3
        J=(1+2*h)/3
        L=((h+2*g)+R*(z+2*g))/3
        Z=v+u*u*J-2*u*L
        A=F(4,3)+R-u/3+delta
        assert A==F(77,30) and Z>=0
        D=-F(77,20)*h+Z/(4*delta)-w1*(2*x1-y1-1)-w2*(2*x2-y2-1)
        yield j,D,Z

def certificate():
    rows=list(islice(coefficients(),255))
    assert rows[-1][0]==510
    assert all(d<goal for _,d,_ in rows)
    j,D,_=max(rows,key=lambda row:row[1])
    assert (j,D)==(4,F(12964422732846639781,27000000000000000000))
    # Bounds on P_j at t=0,1/4,1/2, and at the two angular tests.
    for t in (F(0),F(1,4),F(1,2)):
        assert F(5,2)**2*(1-t*t)>=4
    for t in (t1,t2,2*t1*t1-1,2*t2*t2-1):
        assert 15**2*(1-t*t)>=4
    N=512
    tail=w1+w2+2*u**2+(F(77,20)*F(5,2)+4*u*(1+R)*F(5,2)
                        +45*(w1+w2))/(N+2)+F(16,3)*(1+R)**2/((N+1)*(N+2))
    assert tail<F(19,40)<goal
    p0=F(249,500)
    result=goal-F(77,20)*(2*p0-1)
    assert result==F(1241,2500)<p0
    print("S^4: %d even degrees 2,...,510 verified."%len(rows))
    print(f"Maximum at j={j}: {D} (about {float(D):.10f}) < {goal}.")
    print(f"Tail at all degrees j>=512: at most {float(tail):.10f} < {goal}.")
    print(f"Contradiction at density {p0}: {result} < {p0}.")

if __name__=='__main__':
    if not __debug__:
        raise SystemExit("Run without -O to enable assertions.")
    gadget()
    angle_geometry()
    angle_comparison()
    certificate()

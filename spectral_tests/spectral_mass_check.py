"""Exact spectral-mass examples. Standard library only, with no floating-point arithmetic."""
from dataclasses import dataclass
from fractions import Fraction as Q
import json
import sys
from pathlib import Path


def require(v, msg):
    if not v:
        raise ArithmeticError(msg)


@dataclass(frozen=True)
class R:
    """a+b*sqrt(3), with rational a and b."""
    a: Q = Q(0)
    b: Q = Q(0)

    def __post_init__(self):
        for k in ('a', 'b'):
            require(isinstance(getattr(self,k), (int,Q)), 'nonexact input')
            object.__setattr__(self, k, Q(getattr(self,k)))

    def __neg__(self):
        return R(-self.a, -self.b)

    def __add__(self, t):
        t = real(t)
        return R(self.a+t.a, self.b+t.b)

    __radd__ = __add__

    def __sub__(self, t):
        return self + (-real(t))

    def __rsub__(self, t):
        return real(t) + (-self)

    def __mul__(self, t):
        t = real(t)
        return R(self.a*t.a+3*self.b*t.b, self.a*t.b+self.b*t.a)

    __rmul__ = __mul__

    def sign(self):
        a,b = self.a, self.b
        if not a and not b:
            return 0
        if a*b < 0:
            dominant = a if a*a > 3*b*b else b
        else:
            dominant = a or b
        return 1 if dominant > 0 else -1

    def label(self):
        if not self.b:
            return str(self.a)
        return f"{self.a} {'+' if self.b>0 else '-'} {abs(self.b)}*sqrt(3)"


def real(x):
    return x if isinstance(x,R) else R(x)


Z, O, h = R(0), R(1), R(Q(1,2))
# A complex number is a pair (real part, imaginary part). The entries of
# a trace-one test X are [p, conjugate(z)] in row 1 and [z, 1-p] in row 2.
axes = [(O,Z),(-h, R(0,Q(1,2))),(-h,R(0,Q(-1,2)))]


def mul(z,t):
    a,b=z
    c,d=t
    return a*c-b*d,a*d+b*c


def abs2(z):
    x,y=z
    return x*x+y*y


def dot(z,t):
    return z[0]*t[0]+z[1]*t[1]


def det(A):
    n=len(A)
    if n==1:
        return A[0][0]
    return sum(((-1)**j*A[0][j]*det([r[:j]+r[j+1:] for r in A[1:]])
                for j in range(n)), Z)


def scores(p,z):
    """q*Xq = 1/2 + Re(conj(omega^j) z)."""
    require(min(p.sign(),(1-p).sign(), (p*(1-p)-abs2(z)).sign())>=0, 'X is not PSD')
    return [h+dot(axis,z) for axis in axes]


def response(v):
    """Probabilities from unnormalized complex coordinates, independent of scores()."""
    a,b=v
    d=abs2(a)+abs2(b)
    require(d.a>0 and not d.b,'positive rational norm squared required here')
    out=[]
    for x,y in axes:
        c,e=mul((x,-y),b)
        out.append(abs2((a[0]+c,a[1]+e))*Q(1,2*d.a))
    return out


def spectrum(p,w):
    # S=diag(2,1) and p=|v_1|^2. det(tI-S+w vv*) is monic quadratic.
    tr=3-w
    d=2-w*(2-p)
    for t in [-2,0,1,2,3]:
        secular=(t-2)*(t-1)+w*(p*(t-1)+(1-p)*(t-2))
        direct=(t-2+w*p)*(t-1+w*(1-p))-w*w*p*(1-p)
        require(secular==direct==t*t-tr*t+d,'rank-one secular polynomial')
    return tr,d


def run():
    x=(O,Z)
    w=R(Q(4,3))
    f=R(Q(5,3))
    require(mul(axes[1],axes[1])==axes[2] and mul(axes[1],axes[2])==x,
            'roots of unity')
    require(all(abs2(a)==O for a in axes),'direction norms')
    require(R(-1,1).sign()==1 and R(3,-2).sign()==-1,'exact sign control')

    # The trace equals the weight of the remaining free point. Its largest
    # eigenvalue must reach f, while its smallest must stay nonnegative.
    tr,d=spectrum(h,w)
    require(tr==f and d==Z, 'saturated trace')
    require(2-2*w==-w*h and w.sign()>0, 'd(p)=w*(p-1/2)')
    for p in [R(Q(1,3)),R(Q(2,3))]:
        trp,dp=spectrum(p,w)
        require(trp==f and dp==w*(p-h),'mass control')
        if (p-h).sign()>0:
            require(dp.sign()>0,'positive determinant excludes total concentration')
        else:
            require(dp.sign()<0,'negative determinant excludes PSD')
    # The relaxed tracial witness supplies the masses. There is no use of S-wX.
    mixed=scores(h,(Z,Z))
    require(mixed==[h,h,h],'relaxed scores')
    wrong=[2-w*h,1-w*h]
    require(wrong==[R(Q(4,3)),R(Q(1,3))] and (f-wrong[0]).sign()>0,
            'false rejection by matrix substitution')

    # A pure witness for q=2 at phase pi/3. No normalization radicals are needed.
    phase=(h,R(0,Q(1,2)))
    require(abs2(phase)==O,'unit phase')
    z=tuple(h*c for c in phase)
    v60=scores(h,z)
    require(abs2(z)==h*h and v60==response((x,phase))==[R(Q(3,4)),R(Q(3,4)),Z],
            'two inequalities, 60-degree witness')
    # A nontrivial transfer from one prescribed direction e1, gain one,
    # node 4/9 and new node 4/3. The old covariance is diag(4/9,0).
    old=Q(4,9)
    eta=Q(4,3)
    require((eta-old)/(eta+old)==Q(1,2) and Q(22,9)-old==2,'one-node transfer')
    # v=(1,e^{i*pi/3})/sqrt(2). An input p is proportional to F^{-1}v,
    # i.e. (2,e^{i*pi/3}). For H=I/2-q q*, the unnormalized pullback
    # is -2 Re(conj(omega^j)*z), while the squared input norm is 5/2.
    p_scores=response(((R(2),Z),phase))
    for axis,score in zip(axes,p_scores):
        pullback = -2*dot(axis,z)
        require(pullback==R(Q(5,2))*(h-score),'pulled-back quadratic measurement')
    require(p_scores==[R(Q(7,10)),R(Q(7,10)),R(Q(1,10))],'nonidentity transfer')
    # A rank-loss path from I/2 preserving the first inequality exactly.
    endpoint=scores(h,(Z,h))
    require(endpoint==response((x,(Z,O)))==[h,R(Q(1,2),Q(1,4)),R(Q(1,2),Q(-1,4))],
            'rank-loss endpoint')
    for t in (R(0),R(Q(1,3)),R(Q(2,3)),O):
        c=scores(h,(Z,t*h))
        require(c[0]==h and (c[1]-h).sign()>=0,'preserved and oriented constraints')
        require(h*h-abs2((Z,t*h))==(1-t*t)*Q(1,4),'determinant on segment')
    require((endpoint[2]-h).sign()<0,'third inequality rejects endpoint')
    # q=3. For every z, the three offsets sum to zero. Nonnegative
    # offsets must all vanish. Two independent equations then force z=0.
    require(all(sum((u[k] for u in axes),Z)==Z for k in (0,1)),'zero offset sum')
    area=det([list(axes[0]),list(axes[1])])
    require(area==R(0,Q(1,2)) and area.sign()!=0,'independence')
    require(h*(1-h)==R(Q(1,4)) and abs2((Z,Z))!=h*(1-h),'no pure witness at z=0')

    # With q=0 and four blocks a support perturbation may fail.
    # W has rows (1,0), (1,1), (1,omega), (1,omega^2); X=W W*/7.
    # Hermitian coordinates D11,D22,Re D12,Im D12. Matrix A maps
    # D to diag(W D W*). A is invertible despite rank X being two.
    A=[[O,Z,Z,Z]]+[[O,O,2*u,2*v] for u,v in axes]
    det4=det(A)
    require(det4.sign()!=0,'four mass constraints span Hermitian dimension four')
    masses=[Q(1,7),Q(2,7),Q(2,7),Q(2,7)]
    require(sum(masses)==1 and all(7*m==a[0].a+a[1].a for m,a in zip(masses,A)),
            'direct q=0 realization by square roots')
    # Repeated eigenvalue S=diag(3,3,1), w=1. Exact vector (3/5,0,4/5).
    # The middle coordinate remains an eigenvector. The other block
    # has diagonal 66/25,9/25 and off-diagonal -12/25.
    for t in [-1,0,1,2,3,4]:
        direct=(t-3)*((t-Q(66,25))*(t-Q(9,25))-Q(12,25)**2)
        secular=(t-3)**2*(t-1)+Q(9,25)*(t-3)*(t-1)+Q(16,25)*(t-3)**2
        require(direct==secular,'repeated block multiplicities')
    return dict(status='PASS',field='Q(sqrt(3),i)',exact_sign_controls=True,
                saturated_free_weight=tr.label(),required_first_mass=h.label(),
                correct_residual_eigenvalues=[tr.label(),'0'],
                mistaken_mixed_subtraction_eigenvalues=[k.label() for k in wrong],
                relaxed_scores=[k.label() for k in mixed],
                nonidentity_pullback_input_scores=[k.label() for k in p_scores],
                two_constraints_phase_60_all_scores=[k.label() for k in v60],
                two_constraints_phase_90_all_scores=[k.label() for k in endpoint],
                three_constraints_pure='impossible',independence_determinant=area.label(),
                zero_constraint_four_blocks_map_determinant=det4.label(),
                repeated_eigenvalue_check=True,off_mass_controls=2)


if __name__=='__main__':
    report=run()
    if len(sys.argv)==2 and sys.argv[1]=='--check':
        expected=json.loads(Path(__file__).with_name('expected.json').read_text(encoding='utf8'))
        require(report==expected,'reference record mismatch')
    else:
        require(len(sys.argv)==1,'use no argument or --check')
    print(json.dumps(report,indent=2,sort_keys=True))

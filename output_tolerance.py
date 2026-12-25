"""Exact controls for equations (30)–(40). No archived result is read."""
import json
from sympy import (Matrix, Rational as Fr, sqrt, eye, zeros, I, simplify, symbols,
                   diag, limit, expand, pi, cos, sin, atan)

def require(good, where):
    if not good:
        raise ArithmeticError(where)

def eq(a,b,where):
    diff = (a-b).applyfunc(simplify) if hasattr(a,'rows') else simplify(a-b)
    require(diff==zeros(*a.shape) if hasattr(a,'rows') else diff==0,where)

def norm2(a):
    return simplify((a.H*a)[0])

def new_block(Q,L,P0,U0,gamma):
    m=P0.rows
    J=eye(m).col_join(L*P0.H)
    N=zeros(m).col_join(L*U0.H)
    W=Q.inv()
    A=(J.H*W*J).applyfunc(simplify)
    M=(A.inv()*(eye(m)/(2*gamma)-J.H*W*N)).applyfunc(simplify)
    R=(M.H*A*M-N.H*W*N).applyfunc(simplify)
    return J,N,A,M,R

def old_scalar():
    one=eye(1)
    Q=Matrix([[2,1],[1,1]])
    J,N,A,M,R=new_block(Q,one/3,one,one,2)
    eq(A,5*one/9,'A')
    eq(M,13*one/20,'M')
    eq(R,one/80,'R')
    target=Fr(9,10)
    radius=sqrt(R[0]/A[0])
    eq(radius,Fr(3,20),'radius')
    require(abs(target-Fr(1,2))<=Fr(1,2),'feasibility without history')
    nearest=M[0]+radius
    eq(nearest,Fr(4,5),'rightmost output')
    eq(target-nearest,Fr(1,10),'distance')
    eq(target-M[0]-radius,Fr(1,10),'dual test at unit weight')
    for y,expected in [(Fr(1,2),0),(Fr(4,5),0),(Fr(3,5),1),(Fr(9,10),-1),(Fr(2,5),-1)]:
        X=J*y+N
        K=Q.row_join(X).col_join(X.H.row_join(one*y/2))
        sg=simplify(K.det())
        require(int(bool(sg>0))-int(bool(sg<0))==expected,'direct determinant')
        eq(sg,Q.det()*(R[0]-A[0]*(y-M[0])**2),'completed determinant')
    e=symbols('epsilon',positive=True)
    _,_,A0,M0,R0=new_block(Matrix.ones(2)+e*eye(2),one/3,one,one,2)
    eq(limit(M0[0],e,0),Fr(1,2),'limit point at singular old block')
    eq(limit(R0[0]/A0[0],e,0),0,'vanishing radius')
    return dict(centre=str(M[0]),radius=str(radius),target=str(target),
                nearest=str(nearest),distance=str(target-nearest),singular_limit='1/2')

def complex_block():
    # Realizable old datum. B is strictly larger than the least covariance.
    B=Matrix([[3,I/2],[-I/2,2]])
    P0=Matrix([1,0]);U0=Matrix([1,I/3])
    Q=B.row_join(U0).col_join(U0.H.row_join(eye(1)))
    for k in range(1,4):
        require(Q[:k,:k].det()>0,'positive old block')
    # Old point 1+i and new point 2+3i.
    L=eye(1)/(3+2*I)
    J,N,A,M,R=new_block(Q,L,P0,U0,2)
    A,M,R=(x.applyfunc(simplify) for x in (A,M,R))
    require(A*R!=R*A,'noncommutation')
    for K in (A,R):
        eq(K,K.H,'Hermitian')
        require(K.det()>0 and K[0,0]>0,'strict positivity')
    P=Matrix([[1,0,Fr(3,5)],[0,1,4*I/5]])
    for U in (zeros(2,3),M*P,Matrix([[I,2,1-I],[1+I,-3,I/3]])):
        X=J*U+N*P
        direct=(U.H*P+P.H*U)/4-X.H*Q.inv()*X
        D=U-M*P
        eq(direct,P.H*R*P-D.H*A*D,'complex completed square')
    # Neglecting conjugation in L must be detected by the fixed direct equations.
    _,_,A1,M1,R1=new_block(Q,L.conjugate(),P0,U0,2)
    bad=(P.H*R1*P-(U-M1*P).H*A1*(U-M1*P)-direct).applyfunc(simplify)
    require(bad!=zeros(3),'negative conjugation control')
    return dict(det_A=str(A.det().simplify()),det_R=str(R.det().simplify()),
                columns=3,noncommuting=True,bad_conjugation_detected=True)

def symmetric():
    # u and v are the half-angle cosine and sine.
    cases=[(1,0),(3/sqrt(10),1/sqrt(10)),(2/sqrt(5),1/sqrt(5)),
           (Fr(4,5),Fr(3,5)),(1/sqrt(2),1/sqrt(2))]
    count=0
    for c,s in cases:
        P=Matrix([[c,c],[s,-s]])
        eq(norm2(P[:,0]),1,'unit column')
        for a in (Fr(0),Fr(1,2),Fr(1)):
            k=Fr(1) if s==0 else min(1,a*c/s)
            C=Matrix([[0,-k],[-a*s/c,0]])
            require(max((C.H*C).diagonal())<=1,'contractive witness')
            Y=P*diag(1-a,1+a)
            E=Y-(eye(2)+C)*P
            value=max(0,a*c-s)
            for j in (0,1):
                eq(norm2(E[:,j]),value**2,'attainment')
            Z=Matrix([[-Fr(1,2),Fr(1,2)],[0,0]]) if value>0 else zeros(2)
            D=P*Z.H
            require(D.rank()<=1,'rank one dual support')
            support=sqrt((D.H*D).trace())
            eq((Z.H*(Y-P)).trace()-support,value,'exact dual distance')
            count+=1
    c=3/sqrt(10);s=1/sqrt(10)
    # Equation (40). Observing only row one retains the dual witness.
    # Observing row two permits zero error for the same pair.
    P=Matrix([[c,c],[s,-s]])
    Y=P*diag(Fr(1,2),Fr(3,2))
    C=Matrix([[0,-1],[-Fr(1,6),0]])
    E=Y-(eye(2)+C)*P
    eq(E[1,:],zeros(1,2),'projected fit on row two')
    z=Matrix([[-Fr(1,2),Fr(1,2)]])
    W=Matrix([[1],[0]])*z
    D=P*W.H
    require(D.rank()==1,'projected rank one support')
    val=c/2-s
    eq((W.H*(Y-P)).trace()-sqrt((D.H*D).trace()),val,'projected dual lower bound')
    eq(E[0,0],-val,'projected primal first column')
    eq(E[0,1],val,'projected primal second column')
    eq(val,1/(2*sqrt(10)),'overlap 4/5')
    require(Fr(4,5)<sqrt(3)/2,'gap test passes')
    # Total rotation needed to reach cos(theta)=3/5 from cos(theta)=4/5.
    # cos(delta)=24/25, sin(delta)=7/25 by angle subtraction.
    eq(Fr(4,5)*Fr(24,25)-Fr(3,5)*Fr(7,25),Fr(3,5),'rotation threshold')
    eq(Fr(7,25)**2+Fr(24,25)**2,1,'unit rotation')
    return dict(cases=count,observed_row_one=str(simplify(val)),observed_row_two='0',minimum_at_four_fifths=str(simplify(val)),
                squared_minimum='1/40',critical_extra_rotation_cosine='24/25')

if __name__=='__main__':
    print(json.dumps({'scalar':old_scalar(),'complex':complex_block(),
                      'lines':symmetric(),'status':'PASS'},indent=2))


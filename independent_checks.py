"""Exact examples for the audit. Run python3 -I -B independent_checks.py with SymPy 1.14.0.
No article code or archived result is imported. This is a finite consistency check.
"""
from sympy import Matrix, eye, diag, zeros, I, sqrt, simplify, Rational as Q
import json

def need(expr, message):
    if not expr:
        raise ArithmeticError(message)

def zero(M, message):
    need(all(simplify(x)==0 for x in M),message)

def triangular():
    # Prescribed directions are e2 and e3. The last two columns concern orthogonal
    # Schur coordinates, not the directions of the corresponding eigenvectors.
    T = Matrix([[0,0,sqrt(15)/2,sqrt(15)/2],
                [sqrt(5),0,sqrt(5)/2,-sqrt(5)/2],
                [0,sqrt(6),0,0]])
    nodes=[5,6,5+I,5+2*I]
    X=T.H*T
    E=-diag(*nodes)
    for i in range(4):
        for j in range(i+1,4):
            E[i,j]=-2*X[i,j]
    D=E+X
    zero(D+D.H, "lossless")
    zero(T*T.H-diag(Q(15,2),Q(15,2),6),"cap")
    for k,t in enumerate(nodes):
        vectors=(E+t*eye(4)).nullspace()
        need(len(vectors)==1,"state ambiguity")
        y=vectors[0]
        p=T*y
        need(simplify((p.H*p)[0])>0, "zero output")
        if k<2:
            zero(p-eye(3)[:,k+1]*sqrt(t),"prescribed line")
        zero(T*(D+t*eye(4)).inv()*T.H*p-p,"spectral transfer")
    need(2*7-5-2*5==-1,"margin")
    return {'fixed':2,'free':2,'cap_squared':'15/2','infeasible_margin_at_7':'-1'}

def same_point():
    # lambda=1, b=2. Both gains are strictly within the transfer disk.
    out={}
    for rho in [Q(1,2), Q(3,5), Q(4,5), Q(1)]:
        P=Matrix([[1,rho],[0,sqrt(1-rho**2)]])
        U=P*diag(Q(1,2),Q(3,2))
        K=(U.H*P+P.H*U)/2
        M=K-U.H*U/2
        c=diag(-Q(1,2),Q(1,2))
        zero(2*M-(P.H*P-c.H*P.H*P*c),"Pick to contraction")
        disc=simplify((2*M).det())
        need(disc==Q(9,16)-Q(25,16)*rho**2,"threshold")
        if rho<=Q(3,5):
            # In the state coordinates with Gram matrix K, the adjoint is K^{-1}U^*.
            L=K.inv()*U.H
            D=L*P-eye(2)
            zero(K*D+D.H*K,"same point construction")
            zero(U*(D+eye(2)).inv()*L*P-U,"same point transfer")
            B=2*eye(2)-U*L
            need(all(B[i,i]>=0 for i in range(2)) and B.det()>=0,"exact cap")
        out[str(rho)]={'contraction_determinant':str(disc),'exact_feasibility':bool(disc>=0),
            'necessary_gap_only':bool(4*(1-rho**2)>=1)}
    return out

def one_cone():
    # Index x is the squared overlap with the prescribed e2 direction.
    out={}
    for x in [Q(25,32),Q(27,32),Q(28,32)]:
        P=Matrix([[0,sqrt(1-x)],[1,sqrt(x)]])
        K=Matrix([[1,2*sqrt(x)/3],[2*sqrt(x)/3,Q(1,2)]])
        M=P*K.inv()*P.H
        S=Q(5,2)*eye(2)-M
        need(S.trace()>0 and bool(simplify(S.det())>=0)==bool(x<=Q(27,32)),"cone cap")
        # Check the transformed Rayleigh quotient independently.
        value=-(1-x)/5+x/27
        need(bool(value<=0)==bool(x<=Q(27,32)),"cone formula")
        out[str(x)]={'det_slack':str(simplify(S.det())),'criterion':str(value)}
    return out

if __name__=='__main__':
    print(json.dumps({'triangular':triangular(),'same_point':same_point(),'cone':one_cone(),'status':'PASS'},indent=2))


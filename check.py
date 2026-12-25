"""Exact checks. Run with Python 3.12 and SymPy 1.14.0. No tolerance, network or external data."""
import json
from sympy import Matrix, Rational as Q, eye, zeros, diag, I, sqrt, simplify, re, conjugate, S
def eq(x,y,msg):
    if isinstance(x,Matrix) or hasattr(x,'shape'):
        if x.shape!=y.shape or any(simplify(t)!=0 for t in x-y): raise ArithmeticError(msg)
    elif simplify(x-y)!=0:raise ArithmeticError(msg)
def test(x,msg):
    if not x: raise ArithmeticError(msg)
def tidy(M): return M.applyfunc(simplify)
def kernel(z,P,U):
    return tidy(Matrix(len(z),len(z),lambda i,j:(U[:,i].H*P[:,j]+P[:,i].H*U[:,j])[0]/(conjugate(z[i])+z[j])))
def covariance(z,P):
    K=kernel(z,P,P)
    test(all(simplify(K[:i,:i].det())>0 for i in range(1,len(z)+1)),'not strictly positive')
    return tidy(P*K.inv()*P.H)
def matrix(M):return [[str(simplify(x)) for x in row] for row in M.tolist()]
def capacity(mu,w):
    m=len(mu);w=sorted(w,reverse=True);mu=sorted(mu)
    return max([max(mu)]+[Q(sum(mu[:k])+sum(w[:k] if k<m else w),k) for k in range(1,m+1)])
def main():
    # The state coordinates use the Gram metric K, so the adjoint of P is K^{-1} P*.
    z=[S(5),S(6)];P=eye(3)[:,1:];A=diag(0,5,6)
    eq(covariance(z,P),A,'initial covariance')
    b=capacity([0,5,6],[5,5]);eq(b,Q(15,2),'optimal cap')
    steps=[]
    def transform(t,x,Qm):
        R=diag(*[1/(t+conjugate(tj)) for tj in x])
        return tidy(eye(Qm.rows)-2*Qm*kernel(x,Qm,Qm).inv()*R*Qm.H)
    probe=S(3)+2*I
    for s in (1,-1):
        new=5+s*I if s==1 else 5+2*I
        v=Matrix([sqrt(3)/2,S(s)/2,0])
        K=kernel(z,P,P)
        L=Matrix.vstack(*[2*P[:,j].H/(conjugate(t)+new) for j,t in enumerate(z)])
        F=tidy(eye(3)-P*K.inv()*L)
        p=tidy(F.inv()*v)
        det_expected=S.One
        for tj in z:det_expected*= (new-tj)/(new+conjugate(tj))
        eq(F.det(),det_expected,'determinant identity')
        pre=transform(probe,z,P)
        rr=diag(*[1/(probe+conjugate(tj)) for tj in z])
        eq(eye(3)-pre.H*pre,4*re(probe)*P*rr.H*K.inv()*rr*P.H,'contraction identity')
        eq(tidy(F*p),v,'projective inverse')
        P=Matrix.hstack(P,p);z.append(new)
        M=covariance(z,P)
        eq(transform(probe,z,P),(eye(3)-2*re(new)*v*v.H/(probe+conjugate(new)))*pre,'inner factor')
        eq(M-A,5*v*v.H,'increment')
        eq(M.trace(),sum(map(re,z)),'trace')
        steps.append(dict(node=str(new),direction=matrix(p),covariance=matrix(M)))
        A=M
    eq(A,diag(b,b,6),'final spectrum')
    K=kernel(z,P,P);adj=tidy(K.inv()*P.H)
    D=tidy(adj*P-diag(*z))
    eq(D.H*K+K*D,zeros(4),'lossless in metric K')
    for i,t in enumerate(z):
        eq((D+t*eye(4))*eye(4)[:,i],adj*P[:,i],'resolvent equation')
        eq(P*(D+t*eye(4)).inv()*adj*P[:,i],P[:,i],'output')
    # Partial sums for the failed cap and its sharp replacement.
    slack=lambda c:[str(Q(j+1)*c-sum([0,5,6][:j+1])-sum([5,5][:j+1])) for j in range(3)]
    test(slack(7)==['2','-1','0'] and slack(b)==['5/2','0','3/2'],'slack test')
    # Singular and dissipative cases, including controls for incompatibility.
    Z=[S(1),S(2)];a=Matrix([[1,1]]);u=Matrix([[Q(1,2),Q(1,3)]])
    Kg=kernel(Z,a,u);eq(Kg.det(),Q(1,162),'dimension drop')
    G=u.H*u
    eq(a.H*u+u.H*a-diag(*Z)*G-G*diag(*Z),2*G,'dissipation')
    test(G.rank()==1,'dimension')
    bad=kernel([S(1),S(1)],a,Matrix([[1,2]]))
    test(bad.det()<0,'contradictory repeated values not rejected')
    dup=kernel([S(1),S(1)],a,a);test(dup.rank()==1,'rank after duplication')
    eq(capacity([0,0],[1,2,3,4]),5,'total must include all nodes')
    eq(capacity([0,0],[2,3,4]),Q(9,2),'free nodes')
    eq(capacity([0,0,0],[10,1]),10,'one big node')
    # Exact scalar checks in a collection of distinct real and complex nodes.
    k=0
    for n in range(1,7):
        for form in (0,1):
            x=[S(i+1)+form*I*i for i in range(n)]
            eq(covariance(x,Matrix([[1]*n]))[0],Q(n*(n+1),2),'scalar sum')
            k+=1
    H=Matrix([[2,1],[1,2]]); fixed=diag(0,1)
    test(H*fixed!=fixed*H,'noncommuting example')
    cap=5-sqrt(7)
    avail=tidy(cap*H.inv()-fixed)
    eq((avail-2*eye(2)).det(),0,'active largest eigenvalue')
    test(0<avail.trace()-2<2,'positive spare capacity')
    # Sharp angular comparison. G=diag(1,0), gamma=b=1, unit orthogonal directions.
    G=diag(1,0); x1=eye(2)[:,0];x2=eye(2)[:,1]
    eq((x1.H*G*x1-x2.H*G*x2)[0],sqrt(1-(x1.H*x2)[0]**2),'angle equality')
    return dict(noncommuting_cap=str(cap),inner_factor_checks=2,orthogonal_bound='attained',status='PASS',alpha=1,minimum_squared_norm=str(b),cap_7_slack=slack(7),
        optimal_slack=slack(b),steps=steps,K=matrix(K),D_in_metric_K=matrix(D),
        exact_scalar_examples=k,dimension_drop=str(Kg.det()),repeated_inconsistent='rejected',
        repeated_consistent_rank=1)
if __name__=='__main__':print(json.dumps(main(),indent=2,sort_keys=True))

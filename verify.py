"""Rational checks for Two-pole reservations (Python >=3.10; no dependencies).
Checks only the scalar implications. No optimization, graph lemmas or floating
point input. Decimal conversions are solely for the human-readable transcript.
"""
from fractions import Fraction as Q
from decimal import Decimal, localcontext


def require(ok, name):
    if not ok:
        raise ArithmeticError(name)


def show(label, value):
    with localcontext() as ctx:
        ctx.prec = 19
        print(f'{label:26} {Decimal(value.numerator) / value.denominator}')


def exp_upper(y):
    require(0 <= y <= 1, 'exponential domain')
    total = term = Q(1)
    for j in range(1, 21):
        term *= y / j
        total += term
    return total + term * y / 21 / (1 - y / 22)


def main():
    rho,a,K,C,eps = map(Q, ('.0495','.1317','11','5','.000037'))
    require(0<rho<Q(1,4) and 0<a<Q(1,3) and K>0,'domain')
    u=2/(1-4*rho); v=u-1; q=1/(1-2*rho); beta=1-3*a; w=q*rho/2
    h=u*a/(2-4*a); k=v+2*h
    ell=max(2*u*q,u*(1+q/2)+h*(1+4*q))
    B0=beta/(1+3*w); D=max((3*q-1)/beta-1,ell/k); tau=1/(1+D)
    d=a/q-rho; f=1-3*rho-tau; single=1-tau-rho
    require(0<d<f<1 and single>0 and 0<tau<1 and 0<B0<K,'thresholds')
    require(1<=q<=2 and 2+4*rho*u==u and 1+4*rho*u==v,'tree rates')
    require(k>=Q(3,2) and 2*h>=u*a and u>=u/2+2*h,'inactive, one path, ends')
    require(ell>=u*(1+q) and ell>=u and D*k>=ell,'normal leakage')
    require((1+D)*beta>=3*q-1 and D*tau==1-tau,'special leakage')
    zmin=1-a-q*tau-w*(B0+K)
    require(zmin>0,'inbound charge bound'); cap=(2+K)/zmin
    b=k+1; X=b+k*D; td=1/(1-3*rho-d)-1; Y=b+k*td
    require(0<td<=D and 2*b-1>=k,'component and slope')
    slope=(D-td)/(f-d)
    A=(2+k+4*Y)/d; A0=max(4*u,(1+k+2*X)/single)
    require(A>=A0 and A>=4*k*slope and A*f>=2+k+4*X,'price envelope')
    require(A*d==2+k+4*Y and A0*single>=1+k+2*X,'step budgets')
    R=3+h+max(k/B0,2*u*w,k)+w*max(k/beta,u)*cap+k*rho*(1+D)/2
    P=X+4*k*slope*rho/2
    S=X+A0*rho/2
    L=X+(2*X+1+k)/K+A0*rho*(Q(1,2)+2/K)
    B1=max(R,P,S,L)
    require(B1*K>=1,'all heavy')
    require(exp_upper(tau)<=C*tau and exp_upper(Q(1))<=C,'Taylor majorants')
    r0=3*rho/(1-3*rho); Ce=20*C/(1-3*rho)
    B2=(b+k*(2*D+r0))/(1+rho)+k*r0
    BM=1+X; BS=1+k*D+h
    require(BM<=B1+B2 and BS<=B1+B2,'grid domination')
    h0=1/rho+Q(1,2); j=A+k*Ce+2*(B1+B2)*h0
    factor=(1+11*rho/8)*j+Q(11,8)*(1+rho)*h0+Q(15,8)
    lhs=eps*factor; slack=Q(1,16)-lhs
    bound=Q(3,2)-eps
    require(B1<Q('11.255') and B2<Q('14.011') and j<1533,'displayed ceilings')
    require(Q('.06171935')<lhs<Q('.06171936'),'displayed interval')
    require(slack>Q('.0007') and bound==Q('1.499963'),'strict contradiction at the stated bound')
    for key in ('rho a K C eps u v q beta w h k ell B0 D tau d f single zmin cap '
                'b X td Y slope A A0 R P S L B1 r0 Ce B2 BM BS h0 j factor lhs '
                'slack bound').split():
        show(key,locals()[key])
    print('Exact LHS:',lhs)
    print('Exact slack:',slack)
    print('PASS: exact arithmetic checks.')


if __name__=='__main__':
    main()



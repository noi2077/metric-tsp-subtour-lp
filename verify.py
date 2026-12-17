"""Exact scalar verification for 'Paired arcs and parity repair'.

No graph, sampling or running-time claim is checked by this program.
Run with Python 3.10+; no third-party packages are used.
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
    # Starting at term 21 the next/current ratio is at most y/22.
    return total + term * y / 21 / (1 - y / 22)


def main():
    # Section 6, (11)-(15).
    rho, d, alpha, K, ell, theta, C = map(Q, (
        '.0176', '.00268', '.079', '7.8', '.629', '4.41', '4.39'))
    eps = Q(1129, 10**8)
    a = 1 - rho - d
    eta = rho + (1 + theta) * d
    beta = (1 - alpha) * a / 2
    D = 1 / beta
    p0 = 2*d / a
    f = a - 2*rho - K*eta - ell
    t = (1 - ell) / (ell - beta)
    k = 12 + 8*t
    z0 = (a/2 - 2*rho - K*eta) / (a - rho)
    gamma = eta*(2 + K) / (a*z0)
    v = 2*rho / a
    require(0 < rho < Q(1, 3) and d > 0 and 0 < alpha < 1, 'domain')
    require(K > 2 and theta >= 0 and 0 < beta < ell < 1, 'thresholds')
    require(0 < p0 < 1 and 0 < a - 2*rho < 1 and 0 < z0 < 1, 'prices')
    require(0 < v < 1 and f > d, 'fast threshold')
    slow_slack = alpha*a - d*k
    fast_slack = 2*(f-d)/d - k*(1-p0) - 8*D
    require(slow_slack > Q('.0005106') and fast_slack > Q('.3545'), '(14)')
    # Section 8, (27)-(28).
    t0 = beta / (1 + beta)
    require(exp_upper(t0) < C*t0 and exp_upper(Q(1)) < C, 'exponential bounds')
    r0 = 3*rho / (1 - 3*rho)
    Ce = 20*C / (1 - 3*rho)
    # Section 9: collect each cost type separately.
    h0 = 1/rho + Q(1, 2)
    A0 = 2/d + 2*Ce
    BL0 = 3 + 4*D + 4*r0 + 2 + max(0, max(2*D, 2*t) - theta) + gamma
    BH0 = 3 + 4*r0 + 3/K + (3+4*D)*(1+2/K)
    coefficients = (BL0/(1-v)+3, BH0/(1-v), (3+2*D)/(1-v)+1, 2*D/(1-v)+1)
    B = max(coefficients)
    J0 = (2*d + rho)/(a - 2*rho)
    J1 = (A0 + v*h0)/(1 - v) + 2*h0*B
    R = J0 + J1*eps
    lhs = (1 + 11*rho/8)*R + 11*(1+rho)*h0*eps/8 + 15*eps/8
    margin = Q(1, 16) - lhs
    target = Q(3, 2) - eps
    require(margin == Q(302210151463190650597142633,
                        16826479497581128100000000000000) > 0, '(30)')
    require(15*target - (22 + 11*(1+rho)*h0*eps + (8+11*rho)*R) == 8*margin,
            'conversion from (7) to (30)')
    for key, value in [('candidate', target), ('slow slack', slow_slack),
                       ('fast slack', fast_slack), ('J0', J0), ('J1', J1),
                       ('R(eps)', R), ('left of (30)', lhs), ('margin', margin)]:
        show(key, value)
    print('exact margin:', margin)
    # Check the numerical substitution in Proposition 7, not the universal proof.
    eps0, root, q = Q(9, 250000), Q(3, 500), Q(7, 5)
    require(root**2 == eps0 and q**2 < 2, 'lower bound on sqrt(2)')
    require((4+8*q)*root + 16*eps0 == Q(1434,15625) > Q(1,16), 'limit')
    print('PASS: scalar implications only. The combinatorial proof is not machine checked.')


if __name__ == '__main__':
    main()

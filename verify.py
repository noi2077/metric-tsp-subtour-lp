"""Scalar certificate for the direction-and-flow manuscript. Python >=3.10, no dependencies.
Checks rational inequalities only; it does not certify the cited results or proof steps.
"""
from fractions import Fraction as F
from math import factorial
if not __debug__: raise ValueError('Enable assertions')
def f(s): return F(str(s))
def psi(x): return x*(1-x/2)
def inv_exp(x): return 1/sum(x**i/factorial(i) for i in range(25))
def show(desc,x):print(desc, str(x.numerator*10**15//x.denominator)+' / 10^15 (floor)')
D=f('2e-8'); H=f('2.857e-9'); h=f('.00467695582122'); s=f('1.75787708346393'); p=f('.00001102426051')
r=f('.00167963135242'); k=f('5.43519265469476'); gamma=f('2.71398974378901'); omega=f('.01379715841829')
err=f('.00349879158233'); ds=f('.06199670760157'); R=f('.0058'); W=f('8.5e-7'); z=f('.00515')
assert 7*H<D and 2*W<p and R+2*D<f('.005801') and 2*h-R-10*D>f('.0035')
assert f('.5')+h-R-10*D>f('.49') and f('.5')-h-R-10*D>f('.48')
assert 1-inv_exp(f('.498'))>f('.39') and 1-inv_exp(f('.48'))>f('.38')
assert f('.0035')*f('.9965')>f('.0034')
assert f('.01')**2/f('.36')/(1-f('.01')/f('.36'))**2<f('.0003')
assert f('.497')-F(8,27)>f('.2') and f('.0032')*(1-f('.0032')/2)>f('.0031')
assert f('.49')*f('.0034')*f('.0031')*psi(f('.2'))>W
b=f('.00150')/(1+f('.00150')/f('.4911'))
assert f('.434')*f('.0035')*f('.9965')>f('.00150')
assert f('.49')*f('.01')*b*psi(f('.2574')-b*b/f('.4911'))>W
assert f('.98')**2/(f('1.98')+f('.98')**2)>f('.32')
assert f('1.512')+f('.09')**2/(2*f('.248'))<f('1.53')
assert f('.49')*f('.008')*f('.3594')*f('.0013')*f('.9987')>W
assert f('.49')*f('.09')*psi(f('.13'))*psi(f('.0013')*f('.13'))>W
assert 1-inv_exp(f('.47'))>f('.37') and 1-inv_exp(f('.99'))>f('.62')
assert f('.47')*f('.32')>f('.14') and f('.37')*f('.039')>f('.014')
assert f('.48')*f('.002')*f('.14')*f('.97')*psi(f('.014'))>W
assert f('.48')*f('.002')*f('.019')*psi(f('.25'))>W
assert (gamma*h-2*h-12*D)/(f('1.5')-h-3*D)>f('.00209')
assert f('.002')+f('.002')**2/(2*f('.248'))<f('.00209')
assert f('.49')*(1-(f('1.72')+h+4*D+(2*h+f('.02')+R+4*D)/f('.49'))/2)>f('.045')
assert f('.045')-R-5*D>f('.039') and f('.01')/f('.48')<f('.021')
assert f('.5')+h+3*f('.01')+R+2*D<f('.541') and f('.5')+h+omega+2*r+R+4*D<f('.541')
assert (1-R-2*D)*W/(2*p)>f('.038')
qplus=f('.5')+h+20*D; bad=qplus+(1-qplus)*ds+2*D
assert bad<f('.536') and s*bad<f('.942')
assert (f('.75')+f('.002'))**2<f('.566') and s*(f('.5')+f('.036')*f('.566')+14*D)<f('.916')
B=f('.5')+h; V=f('.5')+k*h
assert B<f('.505') and V<f('.526')
assert (f('.942')*f('.25')+f('.916')*f('.276')+z*B)/(1-z)<1-B-2*D
m=err/2+40*D
assert m<f('.002')
def cost(y):
 x=1-y
 assert y>=m and (2*m+3*D)**2 < (x+m)**2*f('.13')
 return 1-s*((1+(x+m)**2*inv_exp(2*x))/2+14*D)
step=F(1,1000); low=f('.453'); ladder=F(0)
for i in range(6,453):
 u=i*step; v=cost(u)
 assert v>0
 ladder+=step*min(v,u*(1-u),f('.038'))
show('integral through .453',ladder)
assert 1-R-f('.541')>low and ladder>z+5*D
# Adjacent link repair, including triangle links.
xi=f('.00002')
assert s*p/(1-D/2)<xi
assert ((4+D+H)*12*xi+4*(21*D+28*(2+H)*xi))/(1-D)<f('.006')
assert f('.38')*f('.0035')*(1-f('.0035')/3)>f('.0013')
assert f('.39')*f('.66')==f('.2574')
assert f('.62')*f('.4147')>f('.25') and f('.62')*f('.42')>f('.25')
assert f('.47')*f('.32')>f('.14') and f('.37')*f('.039')>f('.014')
assert f('.48')+z*f('.505')<(1-z)*(1-f('.505')-2*D)
assert f('.01')-2*D>f('.019')*(f('.5')+h)
assert f('.01')/f('.48')<f('.03')
assert R**2>2*D and f('.05')*f('.95')>f('.038')
assert f('.009')*f('.70')>z+5*D and cost(f('.25'))>f('.0099')
assert f('.01')*f('.99')>f('.009')
long=sum(step*min(cost(min(i*step,f('.8'))),R*(1-R)) for i in range(6,990))
show('integral through .990',long)
assert long>f('.00520')>z+5*D
# Extremal endpoints of the three mean tables, using the conditioned ranges.
lo=f('.5')-h-2*D; hi=f('.5')+h; qmin=f('.5')+h-2*D; c=R+2*D
assert 1-D-hi-c>f('.48') and 1-D-(1-lo)-c>f('.48')
assert 1-D-(f('.5')-h)-c>f('.49') and qmin-D-c>f('.49')
assert 1-R-2*D-(f('.5')-h)>f('.498') and 1+R+3*D+f('.5')-h<f('1.504')
assert 3-c-4*D-2*(f('.5')-h)>f('2.0035') and 3+2*D<f('3.01')
assert 2+R+3*D<f('2.01')
assert 1-R-2*D-(1-qmin)>f('.49') and 2+R+3*D-qmin<f('1.512')
assert 2-R-4*D>f('1.98') and 4+R+3*D-2*qmin<f('2.9965')
assert 3-c-4*D>f('2.99') and 5+2*D-2*qmin<f('3.991')
assert 3-hi-c-4*D>f('2.47') and 4+2*D-2*lo<f('3.02')
assert 1-c-2*D>f('.99') and 2+D-lo+c<f('1.512')
assert 1+R+3*D-lo+f('.01')<f('.53') and lo-f('.01')-3*D>f('.47')
assert f('1.99')-5*D>f('1.98')
assert f('.009')*(1-f('.009')/2)>f('.008')
assert f('.497')-F(8,27)>f('.2')
Delta=F(1,4)-h/2-D/2
J=(1+D)*(2+D-Delta)+2*D*s
assert s-J-f('.006')*H/p>f('.0055')
assert s-(1+D)*max(1+D+f('.31')*s,D+f('.85')*s)-2*D*s-f('.006')*H/p>3*z
assert (1-D)*f('.2')>z*(1+D) and 3*(1-D)>2+H
assert cost(f('.8'))>f('.04') and f('.4')**2>2*D
assert 1-2*h>0 and f('.5')-h-2*omega-4*r-2*D>0
assert (1+D-z-5*D)/(1-z)<1-2*D and (f('.49')+z*(1+D))/(1-z)<1-2*D
assert 2+D-2*(z+5*D)<(1-z)*(2-D/2) and 4*(1-B-2*D)<3-D/2-2*B
assert z*(2+D)/(1-z)<f('.011')
for n,j in [(4,1),(5,F(5,2))]:assert 2+D+n*f('.011')<n-1-D/2-j*B
K=f('10.000001'); assert 5*(2+H)/(1-H)<K and p*z>K*H
ans=(H*p*z-K*H*H/2)/(2+H)**2
show('saving times 10^18',ans*10**18)
assert ans>f('3.03e-17') and f('3.0348439699715e-17')<ans<f('3.0348439699717e-17')

assert z+f('.00035')==f('.0055')
assert f('.49')/(1-z)<1-2*D and f('.4')**2>2*D
assert f('.942')*f('.25')+f('.916')*f('.276')+z*f('.505')<(1-z)*(1-f('.505')-2*D)
assert z+5*D<f('.005159')<ladder
assert f('.4147')*f('.32')>f('.13') and f('.0032')+f('1.9968')==2
ref=F(392029921791,80000000157600000077618000000)
assert f('3.03e-17')>ref*f('6.18')
show('ratio to project benchmark (rounded claim)',f('3.03e-17')/ref)
print('PASS: rational arithmetic only; no verification of the structural or probabilistic lemmas.')

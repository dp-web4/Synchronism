# Independent QUMOND quadrupole (Milgrom 2009 integral form), delta-family of arXiv:2608.03576 Eq. 11
import numpy as np
from scipy.optimize import brentq
GM=1.32712e20
def nu(y,d): return (-np.expm1(-y**(d/2)))**(-1/d)
xi,wx=np.polynomial.legendre.leggauss(400)
def Q2(d,a0,gext):
    e=brentq(lambda y:y*nu(y,d)-gext/a0,1e-6,1e3)     # Newtonian external field / a0
    t,wt=np.polynomial.legendre.leggauss(1500)
    lo,hi=np.log(1e-4),np.log(60.); lv=(hi-lo)/2*t+(hi+lo)/2; v=np.exp(lv); w=wt*(hi-lo)/2*v
    V,X=np.meshgrid(v,xi,indexing='ij')
    y=np.sqrt(np.maximum(e*e+V**4+2*e*V**2*X,1e-30))
    f=(nu(y,d)-1)*(e*(3*X-5*X**3)+V**2*(1-3*X**2))
    q=1.5*np.einsum('i,j,ij',w,wx,f)
    return -1.5*a0**1.5/np.sqrt(GM)*q
for d,a0 in [(5,1.45),(1,1.2),(4.1,1.86),(5.5,1.80),(4.1,1.45)]:
    print(d,a0,[round(Q2(d,a0*1e-10,g)*1e27,2) for g in (2.0e-10,2.32e-10,2.48e-10)])

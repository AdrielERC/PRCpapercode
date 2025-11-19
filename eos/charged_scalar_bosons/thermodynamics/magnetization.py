import mpmath as mp

from .charge_density import N0_particles
from .grand_termodynamic_potential import omega_particles, omega0_particles

mp.mp.dps = 85

"""

def M_LLL(t, x, b):
    mb = mp.sqrt(1 + b)
    zp = mp.exp((x - mb) / t)
    zm = mp.exp(-(x + mb) / t)
    fac = mp.sqrt(t) / 4 / (2 * mp.pi * mb)**(3/2)
    return fac * (
        - 2 * b * mb * (mp.polylog(1/2,zp) + mp.polylog(1/2,zm)) +
        4 * t  * (mp.polylog(3/2,zp) + mp.polylog(3/2,zm))
    )




#NO TOCAR

def M_st_particles( t, x, b):

    mB = mp.sqrt(b + 1)
    
    z = mp.exp( (x - mB)/t)
    polylog_1_2 = mp.polylog(1/2, z).real
    polylog_3_2= mp.polylog(3/2, z).real
    #_0 = -mp.sqrt(2)*mp.sqrt(t)*(-b*t*polylog_3_2 + 2*b*mB*polylog_1_2 - 4*t*(b + 1)*polylog_3_2)/(16*mp.pi**(3/2)*(b + 1)**(3/4))
    _0 = mp.sqrt(t) * 1 / (4 * (2 * mp.pi * mB)**(3/2)) * (
        - 2 * b * mB * polylog_1_2 + (4 + 5 * b) * t * polylog_3_2
    )

    def _l(l):
        
        m_l = mp.sqrt(1 + b * (2 * l + 1))
        z_l = mp.exp( (x - m_l)/t)

        polylog_1_2 = mp.polylog(1/2, z_l).real
        polylog_3_2= mp.polylog(3/2, z_l).real

        t1 = (4 + 5 * b * (2 *l + 1)) / (4 * (2 * mp.pi * m_l / t)**(3/2)) * polylog_3_2 
        t2 = - b * (2 * l + 1) / (2 * (2 * mp.pi)**(3/2) * mp.sqrt(m_l/t)) * polylog_1_2

        #print(l, ", ", (t1 + t2) / _0)
        return t1 + t2


    return _0 + mp.nsum(_l, [1, mp.inf], steps = [300, 10])



def M_st_particles_viejo( t, x, b):

    mB = mp.sqrt(b + 1)
    
    z = mp.exp( (x - mB)/t)
    polylog_1_2 = mp.polylog(1/2, z).real
    polylog_3_2= mp.polylog(3/2, z).real
    #_0 = -mp.sqrt(2)*mp.sqrt(t)*(-b*t*polylog_3_2 + 2*b*mB*polylog_1_2 - 4*t*(b + 1)*polylog_3_2)/(16*mp.pi**(3/2)*(b + 1)**(3/4))
    _0 = mp.sqrt(t) * 1 / (4 * (2 * mp.pi * mB)**(3/2)) * (
        - 2 * b * mB * polylog_1_2 + (4 + 5 * b) * t * polylog_3_2
    )

    def _n(n):
        gn = mp.exp(b*n/(t*mB))
        gamma = b/(t*mB)
        zn = z ** n
        
        #fac = zn * mp.sqrt(t) / ( 8 * mp.sqrt(2) * mB**(5/2) * (gn - 1)**2 * mp.pi ** (3/2) * n **(3/2)    )

        #line = 2*b*(1 + b - 3*gn - 2*b*gn)*n + (4 + 5*b)*(-1 + gn)*mB*t

        #return fac * line

        fac = mp.power( t / (2 * mp.pi * mB * n), 3/2) * zn / 4 * 1 / (gn - 1) ** 2

        term1 = 4 + 5 * b - 2 * n * gamma * (3 + 2 * b) 

        exprss = - 4 + mB * gamma * (2 * mB * n - 5 * t) + gn * term1 

        return fac * exprss


    return _0 + mp.nsum(_n, [1, mp.inf], steps = [10, 2])


    # NOT TOCAR 
"""


def M_LLL(t, x, b):
    mb = mp.sqrt(1 + b)
    """
    zp = mp.exp((x - mb) / t)
    zm = mp.exp(-(x + mb) / t)
    gamma =  b / (mb * t)
    fac = -  mp.sqrt(mb) * (t /  (2 * mp.pi ) )**(3/2)
    return fac * (
        gamma / 2 * mp.polylog(1/2, zp).real - mp.polylog(3/2, zp).real  + 
        gamma / 2 * mp.polylog(1/2, zm).real - mp.polylog(3/2, zm).real 
    )
    """
    return (
        - omega0_particles(t, x, b) / b - 1 / (2 * mb) * N0_particles(t, x, b) 
        - omega0_particles(t, - x, b) / b - 1 / (2 * mb) * N0_particles(t,- x, b) 
    )


def __G(x):
    q = mp.exp(x)
    return (1 - x / 2 + q * (3 * x / 2 - 1)) / (q - 1)**2



def M_st_particles( t, x, b):

    mB = mp.sqrt(b + 1)

    
    z = mp.exp( (x - mB)/t)

    fac = -  mp.sqrt(mB) * (t /  (2 * mp.pi ) )**(3/2)

    gamma =  b / (mB * t)

    _0 = gamma / 2 * mp.polylog(1/2, z).real - mp.polylog(3/2, z).real 

    
    def _n(n):
        return  z ** n / n** (3/2) * __G(gamma * n) 

    return  fac * ( _0 + mp.nsum(_n, [1, mp.inf], steps = [10, 2]) )




def M_st(t, x, b):
    return M_st_particles(t, x, b) + M_st_particles(t, - x, b)


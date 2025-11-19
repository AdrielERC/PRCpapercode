import mpmath as mp 



def dEdX_LLL_particles( t,x,b):
    mB = mp.sqrt(b + 1)
    z = mp.exp(x/t - mB/t)
    polylog_1_2 = mp.polylog(1/2, z).real
    polylog_m_1_2 = mp.polylog(-1/2, z).real
    _0 = mp.sqrt(2)*b*(b + 1)**(1/4)*(t*polylog_1_2 + 2*mB*polylog_m_1_2)/(8*mp.pi**(3/2)*mp.sqrt(t))

    return _0


def dEdT_LLL_particles( t, x, b):
    
    mB = mp.sqrt(b + 1)
    z = mp.exp(x/t - mB/t)
    polylog_1_2 = mp.polylog(1/2, z)
    polylog_3_2= mp.polylog(3/2, z)
    polylog_m_1_2 = mp.polylog(-1/2, z)

    _0 = mp.sqrt(2)*b*(b + 1)**(1/4)*(2*t**2*polylog_3_2 - 2*t*(x - mB)*polylog_1_2 + t*(t*polylog_3_2 + 2*mB*polylog_1_2) - 4*mB*(x - mB)*polylog_m_1_2)/(16*mp.pi**(3/2)*t**(3/2))

    return _0 



def dNdT_LLL_particles( t, x, b):

    mB = mp.sqrt(b + 1)
    z = mp.exp(x/t - mB/t)
    polylog_1_2 = mp.polylog(1/2, z).real
    polylog_m_1_2 = mp.polylog(-1/2, z).real
    
    _0 = mp.sqrt(2)*b*(b + 1)**(1/4)*(t*polylog_1_2 - 2*(x - mB)*polylog_m_1_2)/(8*mp.pi**(3/2)*t**(3/2))

    return _0 


def dNdX_LLL_particles( t, x, b):
    mB = mp.sqrt(1 + b)
    z = mp.exp( (x - mB) / t)
    fac = b / mp.sqrt(t) / (2 * mp.pi) ** (3/2)  * mp.sqrt(mB)
    g = mp.exp(b / (t * mB))
    

    def f(n):
        return z ** n * mp.sqrt(n) / (g**n -1)
    
    return fac * ( mp.polylog(-1/2, z).real )


def Cv_LLL_particles(t,x,b):
    dedt = dEdT_LLL_particles(t,x,b) 
    dedx = dEdX_LLL_particles(t,x,b) 

    dndt = dNdT_LLL_particles(t,x,b) 
    dndx = dNdX_LLL_particles(t,x,b) 

    return dedt - dedx * dndt  / dndx

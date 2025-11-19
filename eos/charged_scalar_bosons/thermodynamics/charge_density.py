import mpmath as mp


def N( t,  x,  b):
    
    mB = mp.sqrt(1 + b)
    zp = mp.exp((x - mB) / t)
    zm = mp.exp(-(x + mB) / t)
    fac = b * mp.sqrt(t * mB) / (2 * mp.pi) ** (3/2) 
    g = mp.exp(b / (t * mB))
    n0 = fac * (mp.polylog(mp.mpf('0.5'), zp) - mp.polylog(mp.mpf('0.5'), zm)).real

    def f(n):
        return (zp ** n - zm ** n) / (mp.sqrt(n)) / (g ** n - 1)

    if t < 1e-4 * mB:
        return n0

    suma = mp.nsum(f, [1, mp.inf], steps=[60, 10])
    return n0 + fac * suma



def N_particles( t,  x,  b):
    
    mB = mp.sqrt(1 + b)
    zp = mp.exp((x - mB) / t)
    fac = b * mp.sqrt(t * mB) / (2 * mp.pi) ** (3/2) 
    g = mp.exp(b / (t * mB))
    n0 = fac * (mp.polylog(mp.mpf('0.5'), zp)).real

    def f(n):
        return (zp ** n ) / (mp.sqrt(n)) / (g ** n - 1)

    suma = mp.nsum(f, [1, mp.inf], steps=[60, 10])
    return n0 + fac * suma




#########################################################################################################################33


def f_particles( t, x, b, n, p3):
    beta = 1 / t
    eps = mp.sqrt(p3 **2 + 1 + b *(2 * n + 1))
    return 1 / (mp.exp( beta * (eps - x)) - 1)

def Ngs_particles( t, x, b, p0 = None):
    if p0 ==  None:
        p0 =  1e-4
    f0 = lambda p3 : f_particles(t, x, b, 0, p3)
    mp.mp.dps = 50
    return b / (2 * mp.pi **2) * mp.quadgl(f0, [0, p0])

def Ngs_pt_particles( t, x, b, p0 = None):
    if p0 ==  None:
        p0 =  1e-4
    mp.mp.dps = 100
    mB = mp.sqrt(1 + b)
    fac = b * mp.sqrt(mB * t) / (2 * mp.pi) ** (3/2)
    z = mp.exp( (x - mB) / t)
    alpha = p0 / mp.sqrt(2 * mB * t)
    f = lambda n: z**n / mp.sqrt(n) * mp.erf(alpha * mp.sqrt(n))
    suma = mp.nsum(f, [1, mp.inf], steps = [50, 2])
    mp.mp.dps = 50
    return fac * suma



def N0_particles( t,x,b):
    mB = mp.sqrt(1 + b)
    z = mp.exp( (x - mB) / t)
    fac = b * mp.sqrt(t) / (2 * mp.pi) ** (3/2)  * mp.sqrt(mB)
    g = mp.exp(b / (t * mB))
    return  fac * mp.polylog(1/2, z).real


#######################################################################################################################3






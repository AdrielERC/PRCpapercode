import mpmath as mp

def omega_particles( t,x,b):

    mB = mp.sqrt(1 + b)
    z = mp.exp( (x - mB) / t)
    fac = - b * mp.sqrt(mB) * (t / (2 * mp.pi))**(3/2) 
    g = mp.exp(b / (t * mB))
    def f(n):
        return  z **n / n ** (3 / 2) / (g - 1)
    
    return   fac * (  mp.polylog(3/2,z).real +  mp.nsum(f, [1, mp.inf], steps = [10, 2])  ) 


def omega0_particles( t,x,b):

    mB = mp.sqrt(1 + b)
    z = mp.exp( (x - mB) / t)
    fac = - b * mp.sqrt(mB) * (t / (2 * mp.pi))**(3/2) 
    
    
    return   fac * (  mp.polylog(3/2,z).real ) 



def Omega(t,x,b):
    return omega_particles(t,x,b) + omega_particles(t, -x, b)



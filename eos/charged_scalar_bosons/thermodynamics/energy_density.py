import mpmath as mp


def E_particles( t, x, b):
    mB = mp.sqrt(b + 1)
    z = mp.exp(x/t - mB/t)
    polylog_1_2 = mp.polylog(1/2, z).real
    polylog_3_2= mp.polylog(3/2, z)
    e0 = mp.sqrt(2)*b*mp.sqrt(t)*(b + 1)**(1/4)*(t*polylog_3_2 + 2*mB*polylog_1_2)/(8*mp.pi**(3/2))

    def f(n):
        gn = mp.exp(b*n/(t*mB))
        return mp.sqrt(2)*b*mp.sqrt(t)*(4*b*n*gn - 2*b*n + 2*n*gn - 2*n + t*mB*gn - t*mB)*z**n/(8*mp.pi**(3/2)*n**(3/2)*(b + 1)**(1/4)*(gn**2 - 2*gn + 1))

    return e0 + mp.nsum(f, [1, mp.inf], steps = [10, 2])

def E(t,x,b):
    return E_particles(t,x,b) + E_particles(t, -x, b)

####################################################################################################333


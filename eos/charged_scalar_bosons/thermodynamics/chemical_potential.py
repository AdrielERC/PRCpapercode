from .charge_density import N_particles, N
import mpmath as mp 


######################################################################################################################3
"""Chemical Potential"""


def X(rho, t, b, verbose = False):
    mB = mp.sqrt(1 + b)
    
    try:
        # Find the root
        root = mp.findroot(
            lambda x: N(t, (1- mp.exp(x)) * mB, b) - rho,  (-mp.mp.dps, 0) ,
            verbose= verbose, 
            solver = 'ridder',
            tol = mp.mpf(1e-36),#mp.power(10, -mp.mp.dps + 10),
            maxsteps = 6000,
            #verify = True
        ) 
        return (1- mp.exp(root)) * mB
    except Exception as e:
        print(f"Fehler als {e} vor t = {t} und b = {b}")
        return mp.nan
    


def X_just_particles(rho, t, b, verbose = False):
    mB = mp.sqrt(1 + b)
    
    try:
        # Find the root
        root = mp.findroot(
            lambda x: N_particles(t, (1- mp.exp(x)) * mB, b) - rho,  (-mp.mp.dps, 10) ,
            verbose= verbose, 
            solver = 'ridder',
            tol = mp.mpf(1e-36),#mp.power(10, -mp.mp.dps + 10),
            maxsteps = 6000,
            #verify = True
        ) 
        return (1- mp.exp(root)) * mB
    except Exception as e:
        print(f"Fehler als {e} vor t = {t} und b = {b}")
        return mp.nan


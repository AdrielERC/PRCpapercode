# %%
import mpmath as mp
import numpy as np
from tqdm import tqdm

mp.mp.dps = 80

folder = ".saved_data//"


def mylogspace(a, b, n):
    return np.array([10 ** x for x in mp.linspace( mp.log10(a), mp.log10(b),n)], dtype = mp.mpf)

def to_mpf(x):
    x_str = f"{x : f}"
    return mp.mpf(x_str)

#######################################################################################################################3
"""Vacio"""

def w_v(b):
    integrand = lambda x : 1 / x ** 2 * ( 1 /  mp.sinh(b * x) - 1 / (b * x) + b * x / 6) * mp.exp(- x)
     
    return - b / (16 * mp.pi ** 2)  * mp.quadgl(integrand, [0, mp.inf], tol= 1e-20)

def M_v(b):
    return - mp.diff(w_v, b, 1)

def chi_v(b):
    return  - mp.diff(w_v, b , n = 2)


# The used magnetic field values spann in the range $10^{-6}$ to $10$ times the particle critical magnetic field. If desired, it can be changed.

b_min = to_mpf(1e-6)
b_max = to_mpf(10)

__b_vals = mylogspace(b_min, b_max, 500)


print("Computing Omega_V")
w_vals  = np.array([w_v(b) for b in tqdm(__b_vals)], dtype=mp.mpf)


print("Computing M_V")
m_v_vals  = np.array([M_v(b) for b in tqdm(__b_vals)], dtype=mp.mpf)


file_name = folder + "vacuum_data.dat"


with open(file_name, "w") as file:
    for (b, w, m) in zip(__b_vals, w_vals, m_v_vals):
        print(b, w, m, file = file)



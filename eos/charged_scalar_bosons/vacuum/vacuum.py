import numpy as np 
from scipy.interpolate import CubicSpline
import matplotlib.pyplot as plt
import os


# Set global parameters for Matplotlib
#plt.style.use(['science','ieee'])

plt.rcParams['lines.linewidth'] = 1.8  # Set global line width
plt.rcParams['font.size'] = 10         # Set global font size
plt.rcParams['font.weight'] = 'bold'   # Set font weight to bold
plt.rcParams['text.color'] = 'black'   # Set font color to black
plt.rcParams['axes.labelweight'] = 'bold'  # Set label weight to bold
plt.rcParams['axes.linewidth'] = 1.2   # Set axis linewidth
plt.rcParams['xtick.major.width'] = 1.2  # Major tick width
plt.rcParams['ytick.major.width'] = 1.2  # Major tick width
plt.rcParams['legend.fontsize'] = 10  # Major tick width


folder = "C:\\Users\\adrie\\Documents\\Paper_Plots_SBEC\\Paper_Plots_SBEC\\code\\eos\\charged_scalar_bosons\\vacuum\\"
data = np.loadtxt(folder + "saved_data\\vacuum_data.dat")
"""
try:
    data = np.loadtxt(folder + "vacuum_data.dat")
except:
    os.system(f"python {folder}create_interpolators.py")
"""

_b = data[:,0]
_w = data[:,1]
_m = data[:,2]

W_v = CubicSpline(_b, _w)
M_v = CubicSpline(_b, _m)


def plot_vacuum():

    plt.figure()
    plt.plot(_b, _w)
    plt.xlabel("$b$")
    plt.ylabel("$\\hat{\\Omega}_V$")
    plt.savefig(folder+"W_v.pdf")
    plt.xscale("log")
    plt.show()

    plt.figure()
    plt.plot(_b, _m)
    plt.xlabel("$b$")
    plt.ylabel("$\\hat{M}_V$")
    plt.savefig(folder+"M_v.pdf")
    plt.xscale("log")
    plt.show()
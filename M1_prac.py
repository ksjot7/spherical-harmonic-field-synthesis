import numpy as np
import matplotlib.pyplot as plt
from scipy.special import lpmv
from math import factorial

# -------------------------------------------------
# 1. Schmidt quasi-normalized associated Legendre
# -------------------------------------------------

def schmidt_P(n, m, theta):
    """
    Schmidt quasi-normalized associated Legendre function.
    theta is colatitude in radians.
    """

    x = np.cos(theta)

    # scipy lpmv includes Condon-Shortley (-1)^m
    P = (-1)**m * lpmv(m, n, x)

    # Schmidt normalization
    if m == 0:
        S = 1.0
    else:
        S = np.sqrt(2 * factorial(n-m) / factorial(n+m))

    return S * P


# -------------------------------------------------
# 2. Grid
# -------------------------------------------------

theta = np.linspace(0, np.pi, 181)       # colatitude
phi = np.linspace(0, 2*np.pi, 361)       # longitude

TH, PH = np.meshgrid(theta, phi, indexing='ij')


# -------------------------------------------------
# 3. Degree-1 Gauss coefficients
# -------------------------------------------------

g10 = -30000
g11 = 0
h11 = 0


# -------------------------------------------------
# 4. Calculate degree-1 function
# -------------------------------------------------

P10 = schmidt_P(1, 0, TH)
P11 = schmidt_P(1, 1, TH)

f1 = (
    g10 * P10
    + (g11*np.cos(PH) + h11*np.sin(PH)) * P11
)


# -------------------------------------------------
# 5. Plot
# -------------------------------------------------

plt.figure(figsize=(10, 5))

plt.pcolormesh(
    np.degrees(phi),
    90 - np.degrees(theta),
    f1,
    shading='auto'
)

plt.colorbar(label='Synthetic potential-like value')
plt.xlabel('Longitude (degrees)')
plt.ylabel('Latitude (degrees)')
plt.title('Degree-1 Spherical Harmonic Field')

plt.show()

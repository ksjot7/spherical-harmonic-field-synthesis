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

#g10 = -30000
g11 = - 1500
h11 = 5000
#g20 = 8000
#g21 = -6000
g22 = 4200
#h21 = 3000
h22 = 2500

# -------------------------------------------------
# 4. Calculate degree-1 function
# -------------------------------------------------

P10 = schmidt_P(1, 0, TH)
P11 = schmidt_P(1, 1, TH)

f1 = ( g11 * P11
    + (g11*np.cos(PH) + h11*np.sin(PH)) * P11
)

#4.1 Degree-2
P20 = schmidt_P(2,0, TH)
P21 = schmidt_P(2,1, TH)
P22 = schmidt_P(2,2, TH)

#f2 = ( g20 * P20 + (g21 * np.cos(PH) + h21*np.sin(PH)) * P21 + (g22 * np.cos(2*PH) + h22 * np.sin(2*PH)) * P22)

#Total field
#f = f1 + f2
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
plt.title('Degree-2 Spherical Harmonic Field')

plt.show()

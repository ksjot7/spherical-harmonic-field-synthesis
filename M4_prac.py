import numpy as np
import matplotlib.pyplot as plt
from scipy.special import lpmv
from math import factorial

# -------------------------------------------------
# 1. Schmidt quasi-normalized associated Legendre
#    (valid for 0 ≤ m ≤ n; the branch 0 < m < n is the general m>0 case)
# -------------------------------------------------

def schmidt_P(n, m, theta):
    """
    Schmidt quasi-normalized associated Legendre function.
    theta : colatitude in radians (array or scalar)
    Returns P_n^m (cos θ) under Schmidt quasi-normalization.
    """
    x = np.cos(theta)

    # scipy.special.lpmv includes the Condon-Shortley phase (-1)^m
    # → remove it so that the result matches the geomagnetic convention
    P = (-1)**m * lpmv(m, n, x)

    # Schmidt quasi-normalization factor
    if m == 0:
        S = 1.0
    else:                       # covers the case 0 < m ≤ n  (and therefore 0 < m < n)
        S = np.sqrt(2.0 * factorial(n - m) / factorial(n + m))

    return S * P


# -------------------------------------------------
# 2. Grid
# -------------------------------------------------

theta = np.linspace(0, np.pi, 181)          # colatitude
phi   = np.linspace(0, 2*np.pi, 361)        # longitude
TH, PH = np.meshgrid(theta, phi, indexing='ij')


# -------------------------------------------------
# 3. Gauss coefficients (degree 1 + degree 2)
# -------------------------------------------------

# n=1
g10 = -30000
g11 = -1500
h11 =  5000

# n=2
g20 =  8000
g21 = -6000
h21 =  3000
g22 =  4200
h22 =  2500


# -------------------------------------------------
# 4. Compute the field – explicit terms for 0 ≤ m ≤ n
#    (the m = 1,2 terms illustrate the 0 < m < n / 0 < m ≤ n cases)
# -------------------------------------------------

# Degree 1
P10 = schmidt_P(1, 0, TH)
P11 = schmidt_P(1, 1, TH)          # 0 < m = 1 = n

f1 = (g10 * P10
      + (g11 * np.cos(PH) + h11 * np.sin(PH)) * P11)

# Degree 2
P20 = schmidt_P(2, 0, TH)
P21 = schmidt_P(2, 1, TH)          # 0 < m = 1 < n = 2
P22 = schmidt_P(2, 2, TH)          # 0 < m = 2 = n

f2 = (g20 * P20
      + (g21 * np.cos(PH)   + h21 * np.sin(PH))   * P21
      + (g22 * np.cos(2*PH) + h22 * np.sin(2*PH)) * P22)

# Total synthetic potential-like field
f = f1 + f2


# -------------------------------------------------
# 5. Plot (now the total field; title corrected)
# -------------------------------------------------

plt.figure(figsize=(10, 5))

plt.pcolormesh(np.degrees(phi),
               90 - np.degrees(theta),
               f,
               shading='auto',
               cmap='RdBu_r')

plt.colorbar(label='Synthetic potential-like value')
plt.xlabel('Longitude (degrees)')
plt.ylabel('Latitude (degrees)')
plt.title('Degree-1 + Degree-2 Spherical Harmonic Field\n(Schmidt quasi-normalized, 0 ≤ m ≤ n)')
plt.tight_layout()
plt.show()
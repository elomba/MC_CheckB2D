"""Kolafa-Rottner (2006) hard-disk fluid EoS, Mol. Phys. 104, 3435; arXiv cond-mat/0608356, Sec. 3.2.
Z = beta P/rho as a polynomial in x = y/(1-y), y = pi*rho*sigma^2/4. Coefficients (fit rho_max=0.88) transcribed
from the ar5iv rendering and validated against the paper's Table 1 (simulation Z) in __main__."""
import math
_C = {1: 2.0, 2: 1.12801775, 3: 0.00181895291, 4: -0.0526134737, 5: 0.0504951668, 6: -0.0325433846,
      7: 0.0133946531, 8: 0.00174265604, 9: -0.00944632202, 10: 0.00851111768, 11: -0.0035963525,
      12: 0.000577345106, 19: -1.06399127e-7}

def Z_of_eta(y):
    x = y / (1.0 - y)
    return 1.0 + sum(c * x**i for i, c in _C.items())

def Z_of_rho(rho):
    return Z_of_eta(math.pi * rho / 4.0)

if __name__ == "__main__":
    for rho, z in ((0.40, 2.1514393), (0.50, 2.7601235)):
        print(f"rho={rho}: KR poly={Z_of_rho(rho):.7f}  paper Table 1={z:.7f}  diff={Z_of_rho(rho)-z:.2e}")

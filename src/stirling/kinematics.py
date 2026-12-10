"""Slider-crank kinematics (exact), valid for either piston of the V90 engine.

s(psi)   : piston displacement from its own TDC          [m]
ds/dpsi  : virtual-work lever arm (torque = F * ds/dpsi)  [m]
d2s/dpsi2: acceleration / omega^2 for constant omega      [m]
All derivatives are analytic, so there is no numerical-differentiation noise.
"""
import numpy as np


def _root(r, L, psi):
    return np.sqrt(L**2 - (r * np.sin(psi))**2)


def s(r, L, psi):
    return r * (1 - np.cos(psi)) + L - _root(r, L, psi)


def ds(r, L, psi):
    return r * np.sin(psi) + r**2 * np.sin(psi) * np.cos(psi) / _root(r, L, psi)


def d2s(r, L, psi):
    """Analytic second derivative of s."""
    q = _root(r, L, psi)
    # d/dpsi of  r^2 sin cos / q   (q' = -r^2 sin cos / q)
    term = r**2 * np.cos(2 * psi) / q + (r**2 * np.sin(psi) * np.cos(psi))**2 / q**3
    return r * np.cos(psi) + term


def rod_angle(r, L, psi):
    """Signed rod angle phi: sin(phi) = (r/L) sin(psi)."""
    return np.arcsin(r / L * np.sin(psi))


def s_harmonic(r, psi):
    return r * (1 - np.cos(psi))

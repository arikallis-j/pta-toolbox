import numpy as np
from scipy.special import spherical_jn

from ..analysis import generate_ylm, generate_flm, generate_nl, generate_ell

C_LIGHT = 1/(3.26 * 1.0e3 * 1.0) # kpc/yr
L_KPC = 1.0 # kpc
F_YR = 1.0 # yr

def isotropic_hd(x, norm = 2*np.pi/3):
    return norm * np.where(
        ~np.isclose(x, 1.0), 
        1.0 + 3/2 * (1 - x) * (np.log((1 - x)/2) - 1/6), 
        1.0
    )

def build_scalar_product(phi, theta):
    P = np.array([
        np.sin(theta) * np.cos(phi),
        np.sin(theta) * np.sin(phi),
        np.cos(theta)
    ]).T
    X = P @ P.T
    return X

def F_l(l, y):
    """Float64-версия. l: int или массив int >= 0, y > 0 (float)."""
    l = np.atleast_1d(l).astype(int)
    jl = spherical_jn(l, y)
    # j_{-1}(y) = cos(y)/y, scipy не принимает n < 0
    jlm1 = np.where(l == 0, np.cos(y) / y, spherical_jn(np.maximum(l - 1, 0), y))
    A = y - 1j * l * (l + 1) / 2
    B = l * (l - 1) / 2 + 1j * l * (l**2 - 1) / (2 * y) + 1j * y
    return 1j**l * np.exp(-1j * y) * (A * jlm1 + B * jl)

# Response Matricies

def build_D_alm(phi, theta, lmax):
    n_psr = len(phi)
    nl = generate_nl(lmax)
    D = np.zeros((n_psr, lmax**2), dtype=np.complex128)
    for i in range(n_psr):
        y_lm = generate_ylm(theta[i], phi[i], lmax)
        D[i, :] = 2 * np.pi * nl * y_lm
    return D

def build_D_plm(phi, theta, lmax, lmin=2):
    n_psr = len(phi)
    D = np.zeros((n_psr, lmax**2), dtype=np.complex128)
    for i in range(n_psr):
        y_lm = generate_ylm(theta[i], phi[i], lmax)
        y_lm[:lmin**2:] = 0.0
        D[i, :] = 2 * np.pi * y_lm
    return D

def build_R_alm(phi, theta, rho, f, lmax):
    n_psr = len(phi)
    nl = generate_nl(lmax)
    ell = generate_ell(lmax)
    D = np.zeros((n_psr, lmax**2), dtype=np.complex128)
    for i in range(n_psr):
        y_lm = generate_ylm(theta[i], phi[i], lmax)
        f_l = F_l(ell, y=rho[i]*L_KPC * 2*np.pi*f*F_YR / C_LIGHT)
        D[i, :] = 2 * np.pi * nl * f_l * y_lm
    return D

def build_R_plm(phi, theta, rho, f, lmax):
    n_psr = len(phi)
    nl = generate_nl(lmax)
    ell = generate_ell(lmax)
    D = np.zeros((n_psr, lmax**2), dtype=np.complex128)
    for i in range(n_psr):
        y_lm = generate_ylm(theta[i], phi[i], lmax)
        f_l = F_l(ell, y=rho[i]*L_KPC * 2*np.pi*f*F_YR / C_LIGHT)
        D[i, :] = 2 * np.pi * f_l * y_lm
    return D

# HD Matricies

def calc_G_HD_ideal(phi, theta):
    X_ij = build_scalar_product(phi, theta)
    G_ihd = isotropic_hd(X_ij)
    return G_ihd

def est_Gamma_HD_ideal(phi, theta, lmax):
    D_alm = build_D_alm(phi, theta, lmax)
    G_ihd = D_alm @ D_alm.T.conj()
    return G_ihd

def est_Gamma_HD_real(phi, theta, rho, f, lmax):
    R_alm = build_R_alm(phi, theta, rho, f, lmax)
    G_rhd = R_alm @ R_alm.T.conj()
    return G_rhd

def est_Gamma_HD_cross(phi, theta, rho, f, lmax):
    D_alm = build_D_alm(phi, theta, lmax)
    R_alm = build_R_alm(phi, theta, rho, f, lmax)
    G_chd = D_alm @ R_alm.T.conj()
    return G_chd
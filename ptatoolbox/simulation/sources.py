import numpy as np

from ..analysis import generate_ylm, generate_flm, gc2lr

def generate_CGW(theta, phi, L_amp, R_amp, lmax):
    a_L_lm = L_amp * generate_ylm(theta, phi, lmax, spin=+2)
    a_R_lm = R_amp * generate_ylm(theta, phi, lmax, spin=-2)
    return a_L_lm, a_R_lm

def generate_GWB(A_amp, lmax, key=42):
    rng = np.random.default_rng(key)
    key_G, key_C = rng.integers(0, 2**32 - 1, size=2)
    a_G_lm = A_amp * generate_flm(lmax, key=key_G, lmin=2)
    a_C_lm = A_amp * generate_flm(lmax, key=key_C, lmin=2)
    a_L_lm, a_R_lm = gc2lr(a_G_lm, a_C_lm)
    return a_L_lm, a_R_lm

def generate_white_noise(sigma=1.0, size=1, key=42):
    rng = np.random.default_rng(key)
    return sigma * (
        + 1  * rng.normal(size=size) 
        + 1j * rng.normal(size=size)
    ) / np.sqrt(2)
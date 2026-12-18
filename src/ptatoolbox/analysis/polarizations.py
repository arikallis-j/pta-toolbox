import numpy as np

from .harmonics import generate_nl, generate_ell

def gc2lr(a_G_lm, a_C_lm):
    a_L_lm = 1/2 * (a_G_lm + 1j * a_C_lm)
    a_R_lm = 1/2 * (a_G_lm - 1j * a_C_lm)
    return a_L_lm, a_R_lm

def lr2gc(a_L_lm, a_R_lm):
    a_G_lm = a_L_lm + a_R_lm
    a_C_lm = 1/(1j) * (a_L_lm - a_R_lm)
    return a_G_lm, a_C_lm

def lr2lrgc(a_L_lm, a_R_lm):
    a_G_lm, a_C_lm = lr2gc(a_L_lm, a_R_lm)
    a_LG_lm, a_RG_lm = gc2lr(a_G_lm, np.zeros_like(a_C_lm))
    a_LC_lm, a_RC_lm = gc2lr(np.zeros_like(a_G_lm), a_C_lm)
    return a_LG_lm, a_RG_lm, a_LC_lm, a_RC_lm

def lin2circ(h_P_pix, h_C_pix):
    h_L_pix = 1/np.sqrt(2) * (h_P_pix + 1j*h_C_pix)
    h_R_pix = 1/np.sqrt(2) * (h_P_pix - 1j*h_C_pix)
    return h_L_pix, h_R_pix

def circ2lin(h_L_pix, h_R_pix):
    h_P_pix = 1/np.sqrt(2) * (h_L_pix + h_R_pix)
    h_C_pix = 1/(1j*np.sqrt(2)) * (h_L_pix - h_R_pix)
    return h_P_pix, h_C_pix

def alm2plm(alm, lmax):
    nl = generate_nl(lmax)
    p_lm = nl * alm
    return p_lm
    
def plm2alm(alm, lmax):
    nl = generate_nl(lmax)
    ell = generate_ell(lmax)
    a_lm = np.where(ell >= 2, p_lm/nl, 0.0)
    return a_lm
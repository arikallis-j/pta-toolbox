import numpy as np

def Stokes_I(h_plus, h_cross):
    I = np.abs(h_plus)**2 + np.abs(h_cross)**2
    return I

def Stokes_V(h_plus, h_cross):
    V = -2 * np.imag(h_plus * np.conj(h_cross))
    return V

def Stokes_Q(h_plus, h_cross):
    Q = np.abs(h_plus)**2 - np.abs(h_cross)**2
    return Q

def Stokes_U(h_plus, h_cross):
    U = 2 * np.real(h_plus * np.conj(h_cross))
    return U

def Stokes_P(h_plus, h_cross):
    Q = Stokes_Q(h_plus, h_cross)
    U = Stokes_U(h_plus, h_cross)
    P = Q + 1j*U
    return P

def Stokes_I_lin(h_plus, h_cross):
    Q = Stokes_Q(h_plus, h_cross)
    U = Stokes_U(h_plus, h_cross)
    I_lin = np.sqrt(Q**2 + U**2)
    return I_lin

def Stokes_I_circ(h_plus, h_cross):
    V = Stokes_P(h_plus, h_cross)
    I_circ = np.sqrt(V**2)
    return I_circ

def Stokes_intensities(h_plus, h_cross):
    I = Stokes_I(h_plus, h_cross)
    I_lin = Stokes_I_lin(h_plus, h_cross)
    I_circ = Stokes_I_circ(h_plus, h_cross)
    return I, I_lin, I_circ

def Stokes_parameters(h_plus, h_cross):
    I = Stokes_I(h_plus, h_cross)
    V = Stokes_V(h_plus, h_cross)
    P = Stokes_P(h_plus, h_cross)
    return I, V, P

def Stokes_I_AGCX(h_G_plus, h_G_cross, h_C_plus, h_C_cross):
    h_plus = h_G_plus + h_C_plus
    h_cross = h_G_cross + h_C_cross
    I = Stokes_I(h_plus, h_cross)
    I_g = Stokes_I(h_G_plus, h_G_cross)
    I_c = Stokes_I(h_C_plus, h_C_cross)
    I_x = (I - I_g - I_c)/2
    return I, I_g, I_c, I_x

def Stokes_V_AGCX(h_G_plus, h_G_cross, h_C_plus, h_C_cross):
    h_plus = h_G_plus + h_C_plus
    h_cross = h_G_cross + h_C_cross
    V = Stokes_V(h_plus, h_cross)
    V_g = Stokes_V(h_G_plus, h_G_cross)
    V_c = Stokes_V(h_C_plus, h_C_cross)
    V_x = (V - V_g - V_c)/2
    return V, V_g, V_c, V_x

def Stokes_P_AGCX(h_G_plus, h_G_cross, h_C_plus, h_C_cross):
    h_plus = h_G_plus + h_C_plus
    h_cross = h_G_cross + h_C_cross
    P = Stokes_P(h_plus, h_cross)
    P_g = Stokes_P(h_G_plus, h_G_cross)
    P_c = Stokes_P(h_C_plus, h_C_cross)
    P_x = (P - P_g - P_c)/2
    return P, P_g, P_c, P_x

# def polarizarion_intensities(h_plus, h_cross):
#     I, Q, U, V = Stokes_parameters(h_plus, h_cross)
#     I_l = np.sqrt(Q**2 + U**2)
#     I_c = np.sqrt(V**2)
#     return I_l, I_c

# def polarizarion_angles(h_plus, h_cross):
#     I, Q, U, V = Stokes_parameters(h_plus, h_cross)
#     I_l, I_c = polarizarion_intensities(h_plus, h_cross)
#     psi = 0.5 * np.arctan2(U, Q)
#     chi = 0.5 * np.arctan2(V, I_l)
#     return psi, chi

# def polarizarion_degree(h_plus, h_cross):
#     I, Q, U, V = Stokes_parameters(h_plus, h_cross)
#     P_deg = np.sqrt(np.mean(Q)**2 + np.mean(U)**2 + np.mean(V)**2)/np.mean(I)
#     return P_deg

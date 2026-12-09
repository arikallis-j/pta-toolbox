import numpy as np

def truncated_svd(D, n_modes=None):
    U, s, Vh = np.linalg.svd(D, full_matrices=False)
    k = n_modes if n_modes is not None else len(s)
    return U[:, :k], s[:k], Vh[:k, :].T.conj()  # V_k shape (L^2, k)

def diagonalize(G):
    U, s2, _ = truncated_svd(G)
    s = np.sqrt(s2)
    return U, s

def calc_inv_matrix(A):
    inv_A = np.linalg.inv(A)
    return inv_A

def calc_Fisher_matrix(Delta, inv_N):
    M = Delta.T.conj() @ inv_N @ Delta
    return M

def calc_dirty_response(Delta, inv_N):
    X = Delta.T.conj() @ inv_N
    return X

def calc_clean_response(inv_M, X):
    P = inv_M @ X
    return P

def calc_eigenmode_response(G):
    U, s = diagonalize(G)
    Delta = U * s[np.newaxis, :]
    return Delta

def calc_eigenmode_basis(D, G):
    U, s = diagonalize(G)
    V = D.T.conj() @ (U * 1/s[np.newaxis, :])
    return V
    
def calc_eigenmode_amplitude(zeta, E, Delta):
    inv_N = calc_inv_matrix(E)
    M = calc_Fisher_matrix(Delta, inv_N)
    X = calc_dirty_response(Delta, inv_N)
    inv_M = calc_inv_matrix(M)
    P = calc_clean_response(inv_M, X)
    alpha, H = P @ zeta, inv_M
    return alpha, H



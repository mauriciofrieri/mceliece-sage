from sage.all import GF, PolynomialRing, matrix

def goppa_parameters(m, t):
    """Crea F = GF(2^m), un g irreducible de grado t y el soporte L."""
    F = GF(2**m, 'a')
    R = PolynomialRing(F, 'x')
    g = R.irreducible_element(t)
    L = list(F)
    return F, g, L

def matrix_H_over_F(g, L):
    """H sobre F: entrada (i,j) = L[j]^i / g(L[j])."""
    t = g.degree()
    F = g.base_ring()
    return matrix(F, t, len(L), lambda i, j: L[j]**i / g(L[j]))

def binary_matrix_H(Hq):
    """Expande cada entrada de Hq en sus m bits."""
    m = Hq.base_ring().degree()
    t, n = Hq.dimensions()
    return matrix(GF(2), [[Hq[i, j].polynomial().padded_list(m)[k] for j in range(n)]
                          for i in range(t) for k in range(m)])

def matrix_G(H):
    """Matriz generadora: base del núcleo derecho de H."""
    return H.right_kernel().basis_matrix()
import sys; sys.path.insert(0, "src")
from goppa import *

def test_G_times_H_transpose_is_zero():
    for m, t in [(4, 2), (5, 3)]:
        F, g, L = goppa_parameters(m, t)
        H = binary_matrix_H(matrix_H_over_F(g, L))
        G = matrix_G(H)
        assert (G * H.transpose()).is_zero()
        assert G.nrows() >= len(L) - m * t
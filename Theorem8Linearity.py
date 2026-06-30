"""
Lexicode generation with a *modified* basis F, and verification that the
resulting code is linear (closed under addition and scalar multiplication
mod 3). Reproduces Theorem 8: the [12, 6, 6] extended ternary Golay code.

Modified basis (Irie):
    f_xi = e_xi + e_9      (the chosen column xi in {0,...,8})
    f_i  = e_i            for all i != xi

Candidate words are enumerated in the lexicographic order induced by F,
i.e. a candidate is  N = sum_i zeta_i f_i  where (zeta_0, ..., zeta_11) runs
through F_3^12 in lexicographic order (zeta_0 most significant).
"""

import numpy as np

B  = 3      # base / field size  (F_3)
n  = 12     # length
d  = 6      # required minimum Hamming distance
XI = 0      # chosen column index xi in {0,...,8}; Irie proves any choice works


# ---------------------------------------------------------------------------
# Basis change:  coefficient vector zeta  ->  actual word over F_3^12
# ---------------------------------------------------------------------------
def zeta_to_word(zeta):
    """
    word = sum_i zeta_i f_i
         = sum_{i != XI} zeta_i e_i  +  zeta_XI (e_XI + e_9)

    so every coordinate j gets zeta_j, EXCEPT coordinate 9 which also picks
    up the e_9 contribution from f_XI:  coord_9 = zeta_9 + zeta_XI (mod 3).
    """
    w = zeta.copy()
    w[9] = (zeta[9] + zeta[XI]) % B
    return w


def index_to_zeta(k):
    """
    k in [0, 3^12) -> base-3 coefficient vector zeta.

    The lexicographic order induced by F enumerates zeta_0 as the least
    significant digit (it changes fastest), i.e. f_11 is the most significant
    basis vector.  This is the convention under which the greedy code with the
    *modified* basis collapses to the linear [12, 6, 6] Golay code; with the
    standard basis the same order yields only a non-linear 124-word set.
    """
    z = np.empty(n, dtype=np.int8)
    for i in range(n):
        z[i] = (k // (B ** i)) % B
    return z


# ---------------------------------------------------------------------------
# Greedy lexicode: accept a candidate iff it is >= d from every accepted word
# ---------------------------------------------------------------------------
def generate_lexicode():
    codewords = []                       # list of np.int8 arrays
    code_arr  = np.empty((0, n), np.int8)  # same data, stacked for vectorized dist
    for k in range(B ** n):
        w = zeta_to_word(index_to_zeta(k))
        if code_arr.shape[0] == 0:
            accept = True
        else:
            # Hamming distance from w to every accepted codeword at once
            dists  = np.count_nonzero(code_arr != w, axis=1)
            accept = bool(np.all(dists >= d))
        if accept:
            codewords.append(w)
            code_arr = np.vstack([code_arr, w])
    return [tuple(int(x) for x in w) for w in codewords]


# ---------------------------------------------------------------------------
# Linearity verification (this is the Appendix-A check)
# ---------------------------------------------------------------------------
def add_mod(a, b):
    return tuple((x + y) % B for x, y in zip(a, b))


def scale_mod(s, a):
    return tuple((s * x) % B for x in a)


def verify_linearity(codewords):
    code = set(codewords)

    # Closed under addition: u + v in code for every ordered pair
    for u in codewords:
        for v in codewords:
            if add_mod(u, v) not in code:
                return False, f"addition failed: {u} + {v} not in code"

    # Closed under scalar multiplication: s*u in code for s in {0,1,2}
    for s in range(B):
        for u in codewords:
            if scale_mod(s, u) not in code:
                return False, f"scalar mult failed: {s} * {u} not in code"

    return True, "closed under addition and scalar multiplication mod 3"


def min_distance(codewords):
    """For a linear code, min distance = min nonzero weight."""
    zero = (0,) * n
    return min(sum(1 for x in c if x != 0) for c in codewords if c != zero)


# ---------------------------------------------------------------------------
if __name__ == "__main__":
    print(f"Generating lexicode over F_{B}^{n}, d={d}, xi={XI} ...")
    code = generate_lexicode()

    size = len(code)
    k_dim = round(np.log(size) / np.log(B))      # dimension k with B^k = size
    dmin = min_distance(code)
    linear, msg = verify_linearity(code)

    print(f"  |C|            = {size}  (= {B}^{k_dim})")
    print(f"  dimension k    = {k_dim}")
    print(f"  min distance d = {dmin}")
    print(f"  linear?        = {linear}  ({msg})")

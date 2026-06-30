from itertools import combinations

N = 24          # length
W = 8           # weight
D = 8           # minimum distance

# Fast popcount (Python 3.10+ has int.bit_count); fall back if absent.
try:
    (0).bit_count
    def popcount(x):
        return x.bit_count()
except AttributeError:                                   # pragma: no cover
    def popcount(x):
        return bin(x).count("1")

# ---------------------------------------------------------------------------
# Lexicographic ordering of the weight-W vectors.
#
# A vector is identified with the integer  sum_i z_i * 2^i  (z_0 the least
# significant bit, matching "... z2 z1 z0").  Lexicographic order of the
# codewords is the natural ascending order of these integers.
# ---------------------------------------------------------------------------

def positions_to_int(positions):
    v = 0
    for p in positions:
        v |= (1 << p)
    return v

def weight8_vectors_lex():
    """All weight-8 vectors of length 24, in lexicographic (ascending) order."""
    vectors = [positions_to_int(c) for c in combinations(range(N), W)]
    vectors.sort()
    return vectors

# ---------------------------------------------------------------------------
# Build the constant weight lexicode.
# ---------------------------------------------------------------------------

def build_lexicode():
    code = []
    for v in weight8_vectors_lex():
        ok = True
        for c in code:
            if popcount(v ^ c) < D:     # too close -> reject
                ok = False
                break
        if ok:
            code.append(v)
    return code

# ---------------------------------------------------------------------------
# Verification that a set of weight-8 blocks is a Steiner system S(5,8,24).
# ---------------------------------------------------------------------------

def int_to_block(v):
    return frozenset(i for i in range(N) if (v >> i) & 1)

def verify_steiner(code):
    blocks = [int_to_block(v) for v in code]

    # (a) every block is an octad (weight 8) -- guaranteed by construction.
    assert all(len(b) == W for b in blocks)

    # (b) S(5,8,24) must have C(24,5)/C(8,5) = 42504/56 = 759 blocks.
    expected = 759

    # (c) every 5-subset of {0,...,23} is covered by exactly one block.
    cover = {}
    for b in blocks:
        for quint in combinations(sorted(b), 5):
            cover[quint] = cover.get(quint, 0) + 1

    num_all_quints = 1
    for k, t in enumerate(range(N, N - 5, -1)):     # C(24,5)
        num_all_quints = num_all_quints * t // (k + 1)

    covered_once = (len(cover) == num_all_quints
                    and set(cover.values()) == {1})

    return {
        "num_blocks": len(blocks),
        "num_blocks_ok": len(blocks) == expected,
        "min_pairwise_distance": min(
            popcount(a ^ b) for a, b in combinations(code, 2)
        ) if len(code) > 1 else None,
        "num_5subsets": num_all_quints,
        "every_5subset_covered_exactly_once": covered_once,
        "coverage_multiplicities": sorted(set(cover.values())),
        "is_S_5_8_24": len(blocks) == expected and covered_once,
    }

# ---------------------------------------------------------------------------

if __name__ == "__main__":
    code = build_lexicode()
    result = verify_steiner(code)

    print("Constant weight lexicode  (w=8, d=8, n=24)")
    print("=" * 52)
    print(f"number of codewords (blocks) : {result['num_blocks']}")
    print(f"   expected for S(5,8,24)     : 759   "
          f"-> {'OK' if result['num_blocks_ok'] else 'FAIL'}")
    print(f"minimum pairwise distance    : {result['min_pairwise_distance']}   "
          f"(>= d = {D})")
    print(f"number of 5-subsets of [24]  : {result['num_5subsets']}")
    print(f"each 5-subset in exactly 1   : "
          f"{result['every_5subset_covered_exactly_once']}")
    print(f"coverage multiplicities seen : {result['coverage_multiplicities']}")
    print("-" * 52)
    verdict = "PROVED" if result["is_S_5_8_24"] else "NOT a Steiner system"
    print(f"Theorem 11: the words form an S(5,8,24)  ->  {verdict}")

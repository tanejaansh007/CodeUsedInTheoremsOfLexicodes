from itertools import combinations

N = 12          # length
W = 6           # weight
D = 4           # minimum distance
S = 21          # sum constraint

# ---------------------------------------------------------------------------
# Lexicographic ordering of the weight-W vectors.
#
# A vector is identified with the integer  sum_i z_i * 2^i  (z_0 the least
# significant bit, matching "... z3 z2 z1 z0").  Lexicographic order of the
# codewords is the natural order of these integers.
# ---------------------------------------------------------------------------

def positions_to_int(positions):
    """Set of coordinate indices -> integer with those bits set."""
    v = 0
    for p in positions:
        v |= (1 << p)
    return v

def weight6_vectors_lex():
    """All weight-6 vectors of length 12, yielded in lexicographic order."""
    vectors = [positions_to_int(c) for c in combinations(range(N), W)]
    vectors.sort()                      # lexicographic = ascending integer
    return vectors

def position_sum(v):
    """sum_i ( i * z_i )  for the vector encoded by integer v."""
    return sum(i for i in range(N) if (v >> i) & 1)

def hamming(a, b):
    return bin(a ^ b).count("1")

# ---------------------------------------------------------------------------
# Build the constant weight lexicode with the sum constraint.
# ---------------------------------------------------------------------------

def build_lexicode():
    code = []
    for v in weight6_vectors_lex():
        if position_sum(v) < S:
            continue
        if all(hamming(v, c) >= D for c in code):
            code.append(v)
    return code

# ---------------------------------------------------------------------------
# Verification that a set of weight-6 blocks is a Steiner system S(5,6,12).
# ---------------------------------------------------------------------------

def int_to_block(v):
    return frozenset(i for i in range(N) if (v >> i) & 1)

def verify_steiner(code):
    blocks = [int_to_block(v) for v in code]

    # (a) every block is a hexad (weight 6) -- guaranteed by construction.
    assert all(len(b) == W for b in blocks)

    # (b) S(5,6,12) must have C(12,5)/C(6,5) = 792/6 = 132 blocks.
    expected = 132

    # (c) every 5-subset of {0,...,11} is covered by exactly one block.
    cover = {}
    for b in blocks:
        for quint in combinations(sorted(b), 5):
            cover[quint] = cover.get(quint, 0) + 1

    all_quints = list(combinations(range(N), 5))
    covered_once = all(cover.get(q, 0) == 1 for q in all_quints)
    counts = set(cover.values())

    return {
        "num_blocks": len(blocks),
        "num_blocks_ok": len(blocks) == expected,
        "min_pairwise_distance": min(
            hamming(a, b) for a, b in combinations(code, 2)
        ) if len(code) > 1 else None,
        "num_5subsets": len(all_quints),
        "every_5subset_covered_exactly_once": covered_once
                                              and len(cover) == len(all_quints),
        "coverage_multiplicities": sorted(counts),
        "is_S_5_6_12": (len(blocks) == expected and covered_once
                        and len(cover) == len(all_quints)),
    }

# ---------------------------------------------------------------------------

if __name__ == "__main__":
    code = build_lexicode()
    result = verify_steiner(code)

    print("Constant weight lexicode  (w=6, d=4, n=12, s=21)")
    print("=" * 52)
    print(f"number of codewords (blocks) : {result['num_blocks']}")
    print(f"   expected for S(5,6,12)     : 132   "
          f"-> {'OK' if result['num_blocks_ok'] else 'FAIL'}")
    print(f"minimum pairwise distance    : {result['min_pairwise_distance']}   "
          f"(>= d = {D})")
    print(f"number of 5-subsets of [12]  : {result['num_5subsets']}")
    print(f"each 5-subset in exactly 1   : "
          f"{result['every_5subset_covered_exactly_once']}")
    print(f"coverage multiplicities seen : {result['coverage_multiplicities']}")
    print("-" * 52)
    verdict = "PROVED" if result["is_S_5_6_12"] else "NOT a Steiner system"
    print(f"Theorem 12: the words form an S(5,6,12)  ->  {verdict}")

    # Show the 132 hexads.
    print("\nThe 132 hexads (1-indexed points, as is customary for S(5,6,12)):")
    for v in code:
        pts = [i + 1 for i in range(N) if (v >> i) & 1]
        print("  {" + ", ".join(f"{p:2d}" for p in pts) + "}")

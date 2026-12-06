"""
Self-contained independent verifier for the 4 confirmed codetables.de 2026 records:
  - [120, 6, 98]_9 and punctured [119, 6, 97]_9, [118, 6, 96]_9
  - [[61, 33, 7]]_2 pure qubit stabilizer code from [61, 14]_4 Hermitian self-orthogonal code

Run from the repository root:
    uv run python scripts/verify_all.py
"""

import itertools
import json
import math
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent


# ------------------------------------------------------------------ GF(9) -----
def f9_tables():
    # GF(3)[t] / (t^2 + 1), element a0 + a1*t encoded as a0 + 3*a1
    add = [[0] * 9 for _ in range(9)]
    mul = [[0] * 9 for _ in range(9)]
    for a in range(9):
        a0, a1 = a % 3, a // 3
        for b in range(9):
            b0, b1 = b % 3, b // 3
            add[a][b] = (a0 + b0) % 3 + 3 * ((a1 + b1) % 3)
            mul[a][b] = (a0 * b0 - a1 * b1) % 3 + 3 * ((a0 * b1 + a1 * b0) % 3)
    return add, mul


def check_field_axioms(add, mul, q):
    elems = range(q)
    for a in elems:
        assert add[0][a] == a and mul[1][a] == a
        assert any(add[a][b] == 0 for b in elems)
        if a:
            assert sum(1 for b in elems if mul[a][b] == 1) == 1
        for b in elems:
            assert add[a][b] == add[b][a] and mul[a][b] == mul[b][a]
            if a and b:
                assert mul[a][b] != 0
            for c in elems:
                assert add[add[a][b]][c] == add[a][add[b][c]]
                assert mul[mul[a][b]][c] == mul[a][mul[b][c]]
                assert mul[a][add[b][c]] == add[mul[a][b]][mul[a][c]]
    orders = []
    for a in range(1, q):
        x, o = a, 1
        while x != 1:
            x, o = mul[x][a], o + 1
        orders.append(o)
    assert max(orders) == q - 1


def rank_fq(rows, add, mul, q):
    M = [r[:] for r in rows]
    neg = [next(b for b in range(q) if add[a][b] == 0) for a in range(q)]
    inv = [0] + [next(b for b in range(q) if mul[a][b] == 1) for a in range(1, q)]
    r = 0
    for c in range(len(M[0])):
        p = next((i for i in range(r, len(M)) if M[i][c]), None)
        if p is None:
            continue
        M[r], M[p] = M[p], M[r]
        iv = inv[M[r][c]]
        M[r] = [mul[iv][x] for x in M[r]]
        for i in range(len(M)):
            if i != r and M[i][c]:
                f = neg[M[i][c]]
                M[i] = [add[x][mul[f][y]] for x, y in zip(M[i], M[r])]
        r += 1
    return r


def poly_mul(a, b, add, mul):
    out = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                out[i + j] = add[out[i + j]][mul[x][y]]
    return out


def poly_divmod(a, b, add, mul, q):
    neg = [next(x for x in range(q) if add[y][x] == 0) for y in range(q)]
    inv = [0] + [next(x for x in range(q) if mul[y][x] == 1) for y in range(1, q)]
    a = a[:]
    db = len(b) - 1
    quo = [0] * max(1, len(a) - db)
    for i in range(len(a) - 1, db - 1, -1):
        c = mul[a[i]][inv[b[-1]]]
        quo[i - db] = c
        if c:
            for j in range(db + 1):
                a[i - db + j] = add[a[i - db + j]][mul[neg[c]][b[j]]]
    return quo, a[:db]


def poly_mod(a, mod, add, mul, q):
    _, rem = poly_divmod(a, mod, add, mul, q)
    return rem


def weight_dist_f9(G):
    """Exact weight distribution over all 9^k codewords via the F3-linear expansion."""
    k, n = len(G), len(G[0])
    B = np.zeros((2 * k, 2 * n), dtype=np.int64)
    for i, row in enumerate(G):
        for j, a in enumerate(row):
            a0, a1 = a % 3, a // 3
            B[2 * i, 2 * j], B[2 * i, 2 * j + 1] = a0, a1
            B[2 * i + 1, 2 * j], B[2 * i + 1, 2 * j + 1] = (-a1) % 3, a0
    total = 3 ** (2 * k)
    A = np.zeros(n + 1, dtype=np.int64)
    chunk = 3 ** 10
    digits_all = np.array(list(itertools.product(range(3), repeat=10)), dtype=np.int64)
    for hi in range(total // chunk):
        hd = [(hi // 3 ** e) % 3 for e in range(2 * k - 10)]
        coeff = np.concatenate([digits_all, np.tile(np.array(hd, dtype=np.int64), (chunk, 1))], axis=1)
        cw = (coeff @ B) % 3
        nz = (cw[:, 0::2] != 0) | (cw[:, 1::2] != 0)
        A += np.bincount(nz.sum(axis=1), minlength=n + 1)
    assert int(A.sum()) == 9 ** k and int(A[0]) == 1
    return [int(x) for x in A]


def krawtchouk(q, n, j, w):
    return sum(
        (-1) ** s * (q - 1) ** (j - s) * math.comb(w, s) * math.comb(n - w, j - s)
        for s in range(0, j + 1)
    )


def dual_dist_krawtchouk(A, q):
    n = len(A) - 1
    size = sum(A)
    out = []
    for j in range(n + 1):
        num = sum(A[w] * krawtchouk(q, n, j, w) for w in range(n + 1) if A[w])
        assert num % size == 0
        out.append(num // size)
    return out


def verify_bklc():
    t0 = time.time()
    obj = json.loads((ROOT / "codes/bklc_120_6_98_gf9.json").read_text())
    G = obj["G"]
    q, n, k = obj["q"], obj["n"], obj["k"]
    assert (q, n, k) == (9, 120, 6)
    add, mul = f9_tables()
    check_field_axioms(add, mul, 9)

    assert len(G) == k and all(len(r) == n for r in G)
    assert all(0 <= x < 9 for r in G for x in r)
    rk = rank_fq(G, add, mul, 9)
    assert rk == k

    # Verify quasi-twisted algebraic structure
    cons = obj["construction"]
    m, lam = cons["m"], cons["lambda"]
    h = cons["check_poly_h_low_to_high"]
    neg_lam = next(b for b in range(9) if add[lam][b] == 0)
    xm = [neg_lam] + [0] * (m - 1) + [1]
    g, rem = poly_divmod(xm, h, add, mul, 9)
    assert not any(rem), "h does not divide x^40 - 2"
    row0 = []
    for f in cons["multipliers_f_low_to_high"]:
        row0 += poly_mod(poly_mul(g, f, add, mul), xm, add, mul, 9)
    assert row0 == G[0], "row 0 mismatch"
    for i in range(1, k):
        for b in range(cons["ell"]):
            prev = G[i - 1][b * m:(b + 1) * m]
            exp = [mul[lam][prev[-1]]] + prev[:-1]
            assert exp == G[i][b * m:(b + 1) * m], "constacyclic shift mismatch"

    # Full 9^6 enumeration
    A = weight_dist_f9(G)
    d = next(w for w in range(1, n + 1) if A[w])
    assert d == 98 and A[98] == 5120
    B = dual_dist_krawtchouk(A, 9)
    assert B[0] == 1 and all(x >= 0 for x in B)
    d_dual = next(w for w in range(1, n + 1) if B[w])
    print(f"[PASS] [120, 6, 98]_9: GF(9) axioms, QT structure, rank={rk}, all 9^6={9**6} cw -> d={d}, A_98={A[d]}, d_dual={d_dual}")

    # Punctured [119, 6, 97]_9 and [118, 6, 96]_9
    for p, exp_d in ((1, 97), (2, 96)):
        Gp = [r[:n - p] for r in G]
        rkp = rank_fq(Gp, add, mul, 9)
        Ap = weight_dist_f9(Gp)
        dp = next(w for w in range(1, n - p + 1) if Ap[w])
        assert rkp == 6 and dp == exp_d
        print(f"[PASS] [{n - p}, 6, {dp}]_9 (punctured last {p} coord): rank={rkp}, exact d={dp}, A_{dp}={Ap[dp]}")
    print(f"  Track A verified in {time.time() - t0:.2f}s")


# ------------------------------------------------------------------ GF(4) -----
def f4_tables():
    elems = {0: (0, 0), 1: (1, 0), 2: (0, 1), 3: (1, 1)}
    back = {v: k for k, v in elems.items()}
    add = [[back[(elems[a][0] ^ elems[b][0], elems[a][1] ^ elems[b][1])] for b in range(4)] for a in range(4)]

    def m(a, b):
        a0, a1 = elems[a]
        b0, b1 = elems[b]
        return back[((a0 & b0) ^ (a1 & b1), (a0 & b1) ^ (a1 & b0) ^ (a1 & b1))]

    mul = [[m(a, b) for b in range(4)] for a in range(4)]
    conj = [mul[a][a] for a in range(4)]
    return add, mul, conj


F4A, F4M, F4C = f4_tables()


def qt_rows_f4(ell, s, lam, gs, bc):
    rows = []
    for i in range(s):
        r = [bc] if bc is not None else []
        for g in gs:
            p = (list(g) + [0] * s)[:s]
            for _ in range(i):
                p = [F4M[lam][p[-1]]] + p[:-1]
            r += p
        rows.append(r)
    return rows


def rref_f4(rows):
    M = [r[:] for r in rows]
    inv = [0, 1, 3, 2]
    r = 0
    for c in range(len(M[0])):
        p = next((i for i in range(r, len(M)) if M[i][c]), None)
        if p is None:
            continue
        M[r], M[p] = M[p], M[r]
        iv = inv[M[r][c]]
        M[r] = [F4M[iv][x] for x in M[r]]
        for i in range(len(M)):
            if i != r and M[i][c]:
                f = M[i][c]
                M[i] = [F4A[x][F4M[f][y]] for x, y in zip(M[i], M[r])]
        r += 1
    return M[:r]


def herm(u, v):
    acc = 0
    for a, b in zip(u, v):
        acc = F4A[acc][F4M[a][F4C[b]]]
    return acc


def to_bits(v):
    lo = hi = 0
    for j, a in enumerate(v):
        c0, c1 = {0: (0, 0), 1: (1, 0), 2: (0, 1), 3: (1, 1)}[a]
        lo |= c0 << j
        hi |= c1 << j
    return lo, hi


def weight_dist_f4(G):
    n = len(G[0])
    basis = []
    for g in G:
        basis.append(to_bits(g))
        basis.append(to_bits([F4M[2][a] for a in g]))
    h1 = len(basis) // 2

    def span(bs):
        lo = np.zeros(1, dtype=np.uint64)
        hi = np.zeros(1, dtype=np.uint64)
        for a, b in bs:
            lo = np.concatenate([lo, lo ^ np.uint64(a)])
            hi = np.concatenate([hi, hi ^ np.uint64(b)])
        return lo, hi

    Llo, Lhi = span(basis[:h1])
    Rlo, Rhi = span(basis[h1:])
    A = np.zeros(n + 1, dtype=np.int64)
    for i in range(len(Llo)):
        w = np.bitwise_count((Rlo ^ Llo[i]) | (Rhi ^ Lhi[i]))
        A += np.bincount(w, minlength=n + 1)
    A = [int(x) for x in A]
    assert sum(A) == 4 ** len(G) and A[0] == 1
    return A


def dual_dist_poly(A, q):
    n = len(A) - 1
    total = [0] * (n + 1)
    for w, a in enumerate(A):
        if not a:
            continue
        p1 = [math.comb(n - w, i) * (q - 1) ** i for i in range(n - w + 1)]
        p2 = [math.comb(w, i) * (-1) ** i for i in range(w + 1)]
        prod = np.convolve(np.array(p1, dtype=object), np.array(p2, dtype=object))
        for j, c in enumerate(prod):
            total[j] += a * int(c)
    size = sum(A)
    assert all(x % size == 0 for x in total)
    return [x // size for x in total]


def verify_symplectic(G):
    n = len(G[0])
    pmap = {0: (0, 0), 1: (1, 0), 2: (0, 1), 3: (1, 1)}
    for a in range(4):
        for b in range(4):
            tr_ab2 = F4A[F4M[a][F4C[b]]][F4M[F4M[a][F4C[b]]][F4M[a][F4C[b]]]]
            (ax, az), (bx, bz) = pmap[a], pmap[b]
            assert tr_ab2 == ((ax & bz) ^ (az & bx))
    rows = []
    for g in G:
        for mult in (1, 2):
            v = [F4M[mult][a] for a in g]
            rows.append([pmap[a][0] for a in v] + [pmap[a][1] for a in v])
    H = np.array(rows, dtype=np.int64)
    Om = np.block([
        [np.zeros((n, n), dtype=np.int64), np.eye(n, dtype=np.int64)],
        [np.eye(n, dtype=np.int64), np.zeros((n, n), dtype=np.int64)],
    ])
    assert ((H @ Om @ H.T) % 2 == 0).all()
    vecs = [int("".join(map(str, r)), 2) for r in rows]
    piv = {}
    for v in vecs:
        while v:
            hb = v.bit_length() - 1
            if hb in piv:
                v ^= piv[hb]
            else:
                piv[hb] = v
                break
    return len(piv)


def syndrome_collision_proof(G, d):
    """MacWilliams-free proof that C^perp_H has no nonzero vector of weight <= d - 1."""
    m, n = len(G), len(G[0])
    a = (d - 1) // 2
    b = d - 1 - a
    contrib = np.zeros((n, 4), dtype=np.int64)
    for i in range(n):
        for val in range(4):
            col = [F4M[G[r][i]][F4C[val]] for r in range(m)]
            lo, hi = to_bits(col)
            contrib[i, val] = lo | (hi << m)
    syn_list, wt_list = [np.zeros(1, dtype=np.int64)], [np.zeros(1, dtype=np.int8)]
    for w in range(1, b + 1):
        sups = np.array(list(itertools.combinations(range(n), w)), dtype=np.int64)
        for co in itertools.product((1, 2, 3), repeat=w):
            s = np.zeros(len(sups), dtype=np.int64)
            for p in range(w):
                s ^= contrib[sups[:, p], co[p]]
            syn_list.append(s)
            wt_list.append(np.full(len(sups), w, dtype=np.int8))
    syn = np.concatenate(syn_list)
    wts = np.concatenate(wt_list)
    order = np.argsort(syn, kind="stable")
    s, w = syn[order], wts[order]
    same = s[1:] == s[:-1]
    if same.any():
        starts = np.flatnonzero(np.concatenate([[True], ~same]))
        ends = np.concatenate([starts[1:], [len(s)]])
        lens = ends - starts
        for st, ln in zip(starts[lens > 1], lens[lens > 1]):
            ww = np.sort(w[st:st + ln])
            if int(ww[0]) + int(ww[1]) <= d - 1 and int(ww[0]) <= a:
                return False, len(syn)
    return True, len(syn)


def verify_qecc():
    t0 = time.time()
    check_field_axioms(F4A, F4M, 4)
    assert F4M[2][2] == 3 and F4A[F4A[F4M[2][2]][2]][1] == 0

    obj = json.loads((ROOT / "codes/qecc_61_33_7.json").read_text())
    cons = obj["construction"]
    raw = qt_rows_f4(cons["ell"], cons["s"], cons["lambda"], cons["gs_low_to_high"], cons["border_c"])
    G = rref_f4(raw)
    assert G == obj["G_rref_gf4"], "RREF matrix mismatch vs JSON"
    m, n = len(G), len(G[0])
    k = n - 2 * m
    assert (n, m, k) == (61, 14, 33)

    # Hermitian self-orthogonality and binary symplectic commutation
    assert all(herm(u, v) == 0 for u in raw for v in raw)
    assert all(herm(u, v) == 0 for u in G for v in G)
    rk2 = verify_symplectic(G)
    assert rk2 == n - k

    # Full 4^14 weight distribution + two independent MacWilliams transforms
    A = weight_dist_f4(G)
    wtc = next(w for w in range(1, n + 1) if A[w])
    assert wtc == 28
    B1 = dual_dist_krawtchouk(A, 4)
    B2 = dual_dist_poly(A, 4)
    assert B1 == B2 and B1[0] == 1 and sum(B1) == 4 ** (n - m)
    assert all(B1[w] >= A[w] for w in range(n + 1))
    dq = next(w for w in range(1, n + 1) if B1[w] > A[w])
    assert dq == 7 and B1[7] - A[7] == 3240

    # MacWilliams-free syndrome collision proof
    lb_ok, nsyn = syndrome_collision_proof(G, 7)
    assert lb_ok, "Syndrome collision found for weight <= 6!"

    # Explicit weight-7 dual witness
    wit = [int(ch) for ch in obj["weight_7_dual_witness"]]
    assert len(wit) == n and sum(1 for x in wit if x) == 7
    assert all(herm(g, wit) == 0 for g in G)

    print(
        f"[PASS] [[61, 33, 7]]_2: GF(4) axioms, G*G^dagger=0, H*Omega*H^T=0, F2-rank={rk2}, "
        f"all 4^14={4**14} cw -> wt(C)={wtc} (pure), MacWilliams d={dq} (B_7={B1[7]}), "
        f"syndrome-collision proof ({nsyn:,} syndromes), weight-7 witness verified"
    )
    print(f"  Track B verified in {time.time() - t0:.2f}s")


if __name__ == "__main__":
    verify_bklc()
    verify_qecc()
    print("\nALL 4 CONFIRMED WORLD RECORDS PASSED INDEPENDENT VERIFICATION.")

# New Linear and Qubit Quantum Code Records for `codetables.de` (2026)

This repository contains explicit generator matrices, algebraic constructions, and independent verification scripts (Python and Magma) for **4 new error-correcting code lower-bound records** improving Markus Grassl's live [`codetables.de`](https://www.codetables.de/) tables (checked 2026-12-06):

| Code | Family | Live `codetables.de` (`[d_low, d_up]`) | New `d` | Gain | Construction | Exact Verification |
| :--- | :--- | :---: | :---: | :---: | :--- | :--- |
| **`[120, 6, 98]_9`** | Linear over `GF(9)` | `97-102` | **98** | **+1** | 3-block `lambda=2` quasi-twisted (`m=40`) | Rank 6; all `9^6 = 531,441` codewords (`A_98 = 5120`, `d_dual = 4`) |
| **`[119, 6, 97]_9`** | Linear over `GF(9)` | `96-101` | **97** | **+1** | Puncture last coordinate of `[120, 6, 98]_9` | Rank 6; all `9^6` codewords (`d = 97`) |
| **`[118, 6, 96]_9`** | Linear over `GF(9)` | `95-100` | **96** | **+1** | Puncture last 2 coordinates of `[120, 6, 98]_9` | Rank 6; all `9^6` codewords (`d = 96`) |
| **`[[61, 33, 7]]_2`** | Qubit stabilizer QECC | `6-10` | **7** | **+1** | Pure (`wt(C) = 28`) 1-bordered 4-block QC `[61, 14]_4` | `G G^dagger = 0`, `H Omega H^T = 0`, rank 28, all `4^14` cw + MacWilliams (`B_7 = 3240`) + syndrome-collision proof (`988,384` syndromes) + explicit weight-7 witness |

## Repository Layout

- `codes/bklc_120_6_98_gf9.json`: explicit `6 x 120` generator matrix over `GF(9)`, field definition, and quasi-twisted polynomials for `[120, 6, 98]_9` (and its punctured descendants `[119, 6, 97]_9`, `[118, 6, 96]_9`).
- `codes/qecc_61_33_7.json`: explicit `14 x 61` RREF generator matrix over `GF(4)`, 1-bordered quasi-cyclic generators, field definition, and explicit weight-7 Hermitian-dual witness for `[[61, 33, 7]]_2`.
- `scripts/verify_all.py`: self-contained Python verifier checking all field axioms, algebraic constructions, exact ranks, exact weight distributions, MacWilliams transforms, and the MacWilliams-free syndrome-collision distance proof.
- `scripts/verify_magma.m`: self-contained Magma script constructing both codes directly and asserting exact `MinimumWeight`, `IsZero(G4 * Transpose(G4_conj))`, `PunctureCode`, and `QuantumCode` parameters.

## Quick Verification

### Python (requires `uv`)

```bash
uv run python scripts/verify_all.py
```

Expected runtime: ~5 seconds total.

### Magma

```bash
magma scripts/verify_magma.m
```

## Field Conventions

- **`GF(9) = GF(3)[t] / (t^2 + 1)`**: integer `a` in `0..8` encodes `(a mod 3) + (a // 3) * t`.
- **`GF(4) = GF(2)[w] / (w^2 + w + 1)`**: `0 -> 0`, `1 -> 1`, `2 -> w`, `3 -> w^2 = 1 + w`, with Hermitian conjugation `conj(x) = x^2` and Pauli map `0 -> I, 1 -> X, 2 -> Z, 3 -> Y` (matching `Tr(a * conj(b)) = a_X b_Z + a_Z b_X`).

## Prior-Art Audit and Excluded Codes

All 4 claimed records were checked against live `codetables.de`, 2024-2026 arXiv preprints, Quantavane's public records list, and `gfq-codes` on 2026-12-06. Two transparency notes:

1. **Unchecked databases:** Eric Chen's online quasi-twisted code database returned a MySQL error on every query during the 2026-12-06 audit, and MinT was not queried.
2. **Excluded independent constructions with prior claims:** Our search also independently constructed explicit codes for `[[62, 33, 7]]_2` (by lengthening `[[61, 33, 7]]_2`), `[[34, 12, 7]]_2`, `[[33, 11, 7]]_2`, and `[[55, 33, 6]]_2`. These are excluded from our record claims because Marin Girard (`arXiv:2611.08744`, Nov 2026) already published `[[62, 33, 7]]_2` (`round2-003 / n062_k033_d07`), and Quantavane (`quantavane.com`) published dated parameter claims for `[[34, 12, 7]]_2`, `[[33, 11, 7]]_2`, and `[[55, 33, 6]]_2` in October 2026.

## Disclosure and License

Search code, algebraic sweeps, and independent verification scripts were developed with AI-assisted coding and verification workflows. Released under the MIT License (`LICENSE`).

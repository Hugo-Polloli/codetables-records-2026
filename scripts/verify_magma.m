// Magma verification script for codetables.de 2026 new records:
//   1. [120, 6, 98]_9 and punctured [119, 6, 97]_9, [118, 6, 96]_9
//   2. [[61, 33, 7]]_2 pure qubit stabilizer code from [61, 14]_4 Hermitian self-orthogonal code

// ============================================================================
// 1. Track A: [120, 6, 98]_9 (and punctured [119, 6, 97]_9, [118, 6, 96]_9)
// ============================================================================
F3 := GF(3);
P3<x3> := PolynomialRing(F3);
F9<t> := ext<F3 | x3^2 + 1>;
// Encoding: a in 0..8 -> (a mod 3) + (a div 3)*t
map9 := [F9!0, F9!1, F9!2, t, 1 + t, 2 + t, 2*t, 1 + 2*t, 2 + 2*t];

G9 := Matrix(F9, 6, 120, [
    map9[5], map9[1], map9[7], map9[6], map9[5], map9[2], map9[4], map9[4], map9[5], map9[7], map9[3], map9[6], map9[6], map9[3], map9[5], map9[1], map9[6], map9[7], map9[3], map9[7], map9[2], map9[9], map9[9], map9[3], map9[6], map9[7], map9[8], map9[7], map9[1], map9[8], map9[8], map9[6], map9[1], map9[7], map9[2], map9[1], map9[1], map9[1], map9[1], map9[1], map9[5], map9[4], map9[9], map9[4], map9[3], map9[5], map9[9], map9[5], map9[6], map9[2], map9[1], map9[2], map9[1], map9[9], map9[1], map9[4], map9[6], map9[5], map9[2], map9[5], map9[3], map9[2], map9[4], map9[9], map9[3], map9[6], map9[8], map9[2], map9[3], map9[9], map9[3], map9[7], map9[8], map9[9], map9[2], map9[5], map9[2], map9[3], map9[1], map9[1], map9[5], map9[7], map9[2], map9[5], map9[4], map9[7], map9[2], map9[4], map9[6], map9[2], map9[8], map9[6], map9[4], map9[2], map9[7], map9[4], map9[2], map9[2], map9[4], map9[5], map9[7], map9[6], map9[9], map9[9], map9[4], map9[2], map9[6], map9[7], map9[5], map9[9], map9[2], map9[9], map9[4], map9[5], map9[9], map9[4], map9[8], map9[8], map9[2], map9[1],
    map9[1], map9[5], map9[1], map9[7], map9[6], map9[5], map9[2], map9[4], map9[4], map9[5], map9[7], map9[3], map9[6], map9[6], map9[3], map9[5], map9[1], map9[6], map9[7], map9[3], map9[7], map9[2], map9[9], map9[9], map9[3], map9[6], map9[7], map9[8], map9[7], map9[1], map9[8], map9[8], map9[6], map9[1], map9[7], map9[2], map9[1], map9[1], map9[1], map9[1], map9[1], map9[5], map9[4], map9[9], map9[4], map9[3], map9[5], map9[9], map9[5], map9[6], map9[2], map9[1], map9[2], map9[1], map9[9], map9[1], map9[4], map9[6], map9[5], map9[2], map9[5], map9[3], map9[2], map9[4], map9[9], map9[3], map9[6], map9[8], map9[2], map9[3], map9[9], map9[3], map9[7], map9[8], map9[9], map9[2], map9[5], map9[2], map9[3], map9[1], map9[1], map9[5], map9[7], map9[2], map9[5], map9[4], map9[7], map9[2], map9[4], map9[6], map9[2], map9[8], map9[6], map9[4], map9[2], map9[7], map9[4], map9[2], map9[2], map9[4], map9[5], map9[7], map9[6], map9[9], map9[9], map9[4], map9[2], map9[6], map9[7], map9[5], map9[9], map9[2], map9[9], map9[4], map9[5], map9[9], map9[4], map9[8], map9[8], map9[2],
    map9[1], map9[1], map9[5], map9[1], map9[7], map9[6], map9[5], map9[2], map9[4], map9[4], map9[5], map9[7], map9[3], map9[6], map9[6], map9[3], map9[5], map9[1], map9[6], map9[7], map9[3], map9[7], map9[2], map9[9], map9[9], map9[3], map9[6], map9[7], map9[8], map9[7], map9[1], map9[8], map9[8], map9[6], map9[1], map9[7], map9[2], map9[1], map9[1], map9[1], map9[1], map9[1], map9[5], map9[4], map9[9], map9[4], map9[3], map9[5], map9[9], map9[5], map9[6], map9[2], map9[1], map9[2], map9[1], map9[9], map9[1], map9[4], map9[6], map9[5], map9[2], map9[5], map9[3], map9[2], map9[4], map9[9], map9[3], map9[6], map9[8], map9[2], map9[3], map9[9], map9[3], map9[7], map9[8], map9[9], map9[2], map9[5], map9[2], map9[3], map9[3], map9[1], map9[5], map9[7], map9[2], map9[5], map9[4], map9[7], map9[2], map9[4], map9[6], map9[2], map9[8], map9[6], map9[4], map9[2], map9[7], map9[4], map9[2], map9[2], map9[4], map9[5], map9[7], map9[6], map9[9], map9[9], map9[4], map9[2], map9[6], map9[7], map9[5], map9[9], map9[2], map9[9], map9[4], map9[5], map9[9], map9[4], map9[8], map9[8],
    map9[1], map9[1], map9[1], map9[5], map9[1], map9[7], map9[6], map9[5], map9[2], map9[4], map9[4], map9[5], map9[7], map9[3], map9[6], map9[6], map9[3], map9[5], map9[1], map9[6], map9[7], map9[3], map9[7], map9[2], map9[9], map9[9], map9[3], map9[6], map9[7], map9[8], map9[7], map9[1], map9[8], map9[8], map9[6], map9[1], map9[7], map9[2], map9[1], map9[1], map9[2], map9[1], map9[1], map9[5], map9[4], map9[9], map9[4], map9[3], map9[5], map9[9], map9[5], map9[6], map9[2], map9[1], map9[2], map9[1], map9[9], map9[1], map9[4], map9[6], map9[5], map9[2], map9[5], map9[3], map9[2], map9[4], map9[9], map9[3], map9[6], map9[8], map9[2], map9[3], map9[9], map9[3], map9[7], map9[8], map9[9], map9[2], map9[5], map9[2], map9[6], map9[3], map9[1], map9[5], map9[7], map9[2], map9[5], map9[4], map9[7], map9[2], map9[4], map9[6], map9[2], map9[8], map9[6], map9[4], map9[2], map9[7], map9[4], map9[2], map9[2], map9[4], map9[5], map9[7], map9[6], map9[9], map9[9], map9[4], map9[2], map9[6], map9[7], map9[5], map9[9], map9[2], map9[9], map9[4], map9[5], map9[9], map9[4], map9[8],
    map9[1], map9[1], map9[1], map9[1], map9[5], map9[1], map9[7], map9[6], map9[5], map9[2], map9[4], map9[4], map9[5], map9[7], map9[3], map9[6], map9[6], map9[3], map9[5], map9[1], map9[6], map9[7], map9[3], map9[7], map9[2], map9[9], map9[9], map9[3], map9[6], map9[7], map9[8], map9[7], map9[1], map9[8], map9[8], map9[6], map9[1], map9[7], map9[2], map9[1], map9[3], map9[2], map9[1], map9[1], map9[5], map9[4], map9[9], map9[4], map9[3], map9[5], map9[9], map9[5], map9[6], map9[2], map9[1], map9[2], map9[1], map9[9], map9[1], map9[4], map9[6], map9[5], map9[2], map9[5], map9[3], map9[2], map9[4], map9[9], map9[3], map9[6], map9[8], map9[2], map9[3], map9[9], map9[3], map9[7], map9[8], map9[9], map9[2], map9[5], map9[6], map9[6], map9[3], map9[1], map9[5], map9[7], map9[2], map9[5], map9[4], map9[7], map9[2], map9[4], map9[6], map9[2], map9[8], map9[6], map9[4], map9[2], map9[7], map9[4], map9[2], map9[2], map9[4], map9[5], map9[7], map9[6], map9[9], map9[9], map9[4], map9[2], map9[6], map9[7], map9[5], map9[9], map9[2], map9[9], map9[4], map9[5], map9[9], map9[4],
    map9[1], map9[1], map9[1], map9[1], map9[1], map9[5], map9[1], map9[7], map9[6], map9[5], map9[2], map9[4], map9[4], map9[5], map9[7], map9[3], map9[6], map9[6], map9[3], map9[5], map9[1], map9[6], map9[7], map9[3], map9[7], map9[2], map9[9], map9[9], map9[3], map9[6], map9[7], map9[8], map9[7], map9[1], map9[8], map9[8], map9[6], map9[1], map9[7], map9[2], map9[9], map9[3], map9[2], map9[1], map9[1], map9[5], map9[4], map9[9], map9[4], map9[3], map9[5], map9[9], map9[5], map9[6], map9[2], map9[1], map9[2], map9[1], map9[9], map9[1], map9[4], map9[6], map9[5], map9[2], map9[5], map9[3], map9[2], map9[4], map9[9], map9[3], map9[6], map9[8], map9[2], map9[3], map9[9], map9[3], map9[7], map9[8], map9[9], map9[2], map9[7], map9[6], map9[6], map9[3], map9[1], map9[5], map9[7], map9[2], map9[5], map9[4], map9[7], map9[2], map9[4], map9[6], map9[2], map9[8], map9[6], map9[4], map9[2], map9[7], map9[4], map9[2], map9[2], map9[4], map9[5], map9[7], map9[6], map9[9], map9[9], map9[4], map9[2], map9[6], map9[7], map9[5], map9[9], map9[2], map9[9], map9[4], map9[5], map9[9]
]);

C120 := LinearCode(G9);
assert Length(C120) eq 120;
assert Dimension(C120) eq 6;
d120 := MinimumWeight(C120);
printf "[120, 6]_9: rank = %o, exact MinimumWeight = %o (expected 98)\n", Dimension(C120), d120;
assert d120 eq 98;

C119 := PunctureCode(C120, 120);
d119 := MinimumWeight(C119);
printf "[119, 6]_9: rank = %o, exact MinimumWeight = %o (expected 97)\n", Dimension(C119), d119;
assert Dimension(C119) eq 6 and d119 eq 97;

C118 := PunctureCode(C120, {119, 120});
d118 := MinimumWeight(C118);
printf "[118, 6]_9: rank = %o, exact MinimumWeight = %o (expected 96)\n", Dimension(C118), d118;
assert Dimension(C118) eq 6 and d118 eq 96;

// ============================================================================
// 2. Track B: [[61, 33, 7]]_2 pure qubit stabilizer code over GF(4)
// ============================================================================
F2 := GF(2);
P2<x2> := PolynomialRing(F2);
F4<w> := ext<F2 | x2^2 + x2 + 1>;
// Encoding: 0->0, 1->1, 2->w, 3->w^2 (= 1 + w)
map4 := [F4!0, F4!1, w, w^2];

G4 := Matrix(F4, 14, 61, [
    map4[2], map4[1], map4[1], map4[1], map4[1], map4[1], map4[1], map4[1], map4[1], map4[1], map4[1], map4[1], map4[3], map4[1], map4[4], map4[4], map4[1], map4[1], map4[2], map4[2], map4[1], map4[1], map4[1], map4[3], map4[1], map4[1], map4[4], map4[3], map4[2], map4[3], map4[3], map4[2], map4[1], map4[3], map4[3], map4[3], map4[3], map4[2], map4[3], map4[1], map4[1], map4[1], map4[1], map4[4], map4[3], map4[1], map4[3], map4[1], map4[3], map4[3], map4[4], map4[1], map4[2], map4[1], map4[3], map4[3], map4[4], map4[4], map4[1], map4[3], map4[3],
    map4[1], map4[2], map4[1], map4[1], map4[1], map4[1], map4[1], map4[1], map4[1], map4[1], map4[1], map4[1], map4[4], map4[4], map4[2], map4[1], map4[1], map4[1], map4[2], map4[2], map4[4], map4[4], map4[1], map4[1], map4[3], map4[2], map4[3], map4[3], map4[3], map4[1], map4[2], map4[2], map4[3], map4[1], map4[2], map4[2], map4[4], map4[2], map4[3], map4[3], map4[2], map4[4], map4[1], map4[3], map4[4], map4[3], map4[1], map4[3], map4[2], map4[3], map4[4], map4[2], map4[4], map4[1], map4[2], map4[2], map4[3], map4[2], map4[4], map4[2], map4[2],
    map4[1], map4[1], map4[2], map4[1], map4[1], map4[1], map4[1], map4[1], map4[1], map4[1], map4[1], map4[1], map4[1], map4[4], map4[4], map4[2], map4[1], map4[1], map4[2], map4[4], map4[4], map4[3], map4[4], map4[2], map4[3], map4[1], map4[1], map4[3], map4[4], map4[1], map4[3], map4[4], map4[2], map4[4], map4[3], map4[4], map4[1], map4[4], map4[1], map4[1], map4[1], map4[1], map4[4], map4[2], map4[1], map4[2], map4[2], map4[3], map4[2], map4[3], map4[1], map4[4], map4[4], map4[1], map4[4], map4[4], map4[2], map4[1], map4[3], map4[1], map4[4],
    map4[1], map4[1], map4[1], map4[2], map4[1], map4[1], map4[1], map4[1], map4[1], map4[1], map4[1], map4[1], map4[4], map4[4], map4[3], map4[4], map4[1], map4[1], map4[4], map4[4], map4[4], map4[3], map4[3], map4[2], map4[1], map4[1], map4[1], map4[3], map4[3], map4[1], map4[3], map4[3], map4[2], map4[4], map4[2], map4[1], map4[3], map4[2], map4[4], map4[2], map4[3], map4[2], map4[1], map4[4], map4[2], map4[2], map4[4], map4[1], map4[3], map4[3], map4[3], map4[2], map4[4], map4[3], map4[1], map4[2], map4[2], map4[4], map4[3], map4[3], map4[3],
    map4[1], map4[1], map4[1], map4[1], map4[2], map4[1], map4[1], map4[1], map4[1], map4[1], map4[1], map4[1], map4[3], map4[2], map4[1], map4[3], map4[1], map4[1], map4[2], map4[4], map4[3], map4[4], map4[3], map4[1], map4[4], map4[1], map4[4], map4[2], map4[2], map4[2], map4[1], map4[1], map4[4], map4[4], map4[4], map4[2], map4[1], map4[2], map4[3], map4[2], map4[2], map4[3], map4[2], map4[4], map4[3], map4[4], map4[3], map4[2], map4[3], map4[3], map4[4], map4[2], map4[1], map4[3], map4[1], map4[1], map4[1], map4[2], map4[1], map4[1], map4[3],
    map4[1], map4[1], map4[1], map4[1], map4[1], map4[2], map4[1], map4[1], map4[1], map4[1], map4[1], map4[1], map4[2], map4[4], map4[4], map4[1], map4[1], map4[1], map4[3], map4[4], map4[3], map4[4], map4[4], map4[3], map4[4], map4[2], map4[4], map4[1], map4[3], map4[2], map4[4], map4[2], map4[4], map4[4], map4[2], map4[2], map4[1], map4[3], map4[3], map4[2], map4[4], map4[1], map4[3], map4[3], map4[3], map4[2], map4[3], map4[2], map4[4], map4[2], map4[4], map4[2], map4[1], map4[1], map4[1], map4[3], map4[4], map4[3], map4[1], map4[3], map4[3],
    map4[1], map4[1], map4[1], map4[1], map4[1], map4[1], map4[2], map4[1], map4[1], map4[1], map4[1], map4[1], map4[1], map4[2], map4[4], map4[4], map4[1], map4[1], map4[4], map4[4], map4[3], map4[2], map4[4], map4[1], map4[4], map4[3], map4[3], map4[4], map4[4], map4[4], map4[1], map4[3], map4[2], map4[1], map4[3], map4[1], map4[3], map4[1], map4[2], map4[4], map4[1], map4[1], map4[1], map4[2], map4[4], map4[4], map4[3], map4[4], map4[4], map4[2], map4[1], map4[4], map4[1], map4[3], map4[3], map4[2], map4[3], map4[3], map4[1], map4[3], map4[4],
    map4[1], map4[1], map4[1], map4[1], map4[1], map4[1], map4[1], map4[2], map4[1], map4[1], map4[1], map4[1], map4[3], map4[3], map4[3], map4[4], map4[1], map4[1], map4[4], map4[1], map4[2], map4[1], map4[2], map4[4], map4[2], map4[1], map4[4], map4[4], map4[3], map4[4], map4[1], map4[1], map4[4], map4[2], map4[4], map4[2], map4[3], map4[2], map4[2], map4[1], map4[1], map4[3], map4[1], map4[2], map4[4], map4[3], map4[4], map4[4], map4[1], map4[3], map4[4], map4[4], map4[2], map4[1], map4[2], map4[2], map4[1], map4[2], map4[1], map4[4], map4[2],
    map4[1], map4[1], map4[1], map4[1], map4[1], map4[1], map4[1], map4[1], map4[2], map4[1], map4[1], map4[1], map4[3], map4[1], map4[2], map4[3], map4[1], map4[1], map4[4], map4[1], map4[3], map4[4], map4[1], map4[2], map4[3], map4[3], map4[2], map4[3], map4[3], map4[3], map4[1], map4[2], map4[2], map4[4], map4[3], map4[1], map4[4], map4[2], map4[1], map4[1], map4[4], map4[3], map4[3], map4[2], map4[4], map4[3], map4[2], map4[3], map4[1], map4[2], map4[1], map4[1], map4[2], map4[2], map4[4], map4[3], map4[1], map4[4], map4[4], map4[4], map4[1],
    map4[1], map4[1], map4[1], map4[1], map4[1], map4[1], map4[1], map4[1], map4[1], map4[2], map4[1], map4[1], map4[2], map4[4], map4[3], map4[2], map4[1], map4[1], map4[3], map4[2], map4[2], map4[4], map4[4], map4[1], map4[3], map4[1], map4[2], map4[3], map4[2], map4[3], map4[1], map4[1], map4[3], map4[2], map4[2], map4[1], map4[2], map4[2], map4[3], map4[4], map4[3], map4[3], map4[3], map4[2], map4[1], map4[1], map4[1], map4[3], map4[1], map4[4], map4[1], map4[3], map4[2], map4[2], map4[4], map4[2], map4[2], map4[3], map4[3], map4[2], map4[2],
    map4[1], map4[1], map4[1], map4[1], map4[1], map4[1], map4[1], map4[1], map4[1], map4[1], map4[2], map4[1], map4[4], map4[3], map4[3], map4[3], map4[1], map4[1], map4[2], map4[4], map4[3], map4[3], map4[4], map4[4], map4[3], map4[4], map4[3], map4[4], map4[1], map4[2], map4[4], map4[2], map4[3], map4[3], map4[1], map4[1], map4[4], map4[1], map4[4], map4[1], map4[3], map4[2], map4[3], map4[1], map4[3], map4[3], map4[2], map4[3], map4[4], map4[3], map4[1], map4[2], map4[2], map4[2], map4[1], map4[3], map4[4], map4[1], map4[2], map4[4], map4[1],
    map4[1], map4[1], map4[1], map4[1], map4[1], map4[1], map4[1], map4[1], map4[1], map4[1], map4[1], map4[2], map4[2], map4[3], map4[1], map4[3], map4[1], map4[1], map4[2], map4[3], map4[4], map4[1], map4[3], map4[1], map4[2], map4[2], map4[4], map4[2], map4[4], map4[2], map4[3], map4[4], map4[3], map4[2], map4[2], map4[4], map4[3], map4[2], map4[1], map4[2], map4[4], map4[1], map4[2], map4[3], map4[1], map4[1], map4[1], map4[4], map4[3], map4[3], map4[3], map4[3], map4[2], map4[4], map4[2], map4[4], map4[2], map4[1], map4[4], map4[2], map4[1],
    map4[1], map4[1], map4[1], map4[1], map4[1], map4[1], map4[1], map4[1], map4[1], map4[1], map4[1], map4[1], map4[1], map4[1], map4[1], map4[1], map4[2], map4[1], map4[2], map4[3], map4[3], map4[2], map4[1], map4[2], map4[3], map4[3], map4[2], map4[1], map4[2], map4[3], map4[3], map4[2], map4[1], map4[2], map4[3], map4[3], map4[2], map4[1], map4[2], map4[3], map4[3], map4[2], map4[1], map4[2], map4[3], map4[3], map4[1], map4[3], map4[4], map4[4], map4[3], map4[1], map4[3], map4[4], map4[4], map4[3], map4[1], map4[3], map4[4], map4[4], map4[3],
    map4[1], map4[1], map4[1], map4[1], map4[1], map4[1], map4[1], map4[1], map4[1], map4[1], map4[1], map4[1], map4[1], map4[1], map4[1], map4[1], map4[1], map4[2], map4[3], map4[3], map4[2], map4[1], map4[2], map4[3], map4[3], map4[2], map4[1], map4[2], map4[3], map4[3], map4[2], map4[1], map4[2], map4[3], map4[3], map4[2], map4[1], map4[2], map4[3], map4[3], map4[2], map4[1], map4[2], map4[3], map4[3], map4[2], map4[3], map4[4], map4[4], map4[3], map4[1], map4[3], map4[4], map4[4], map4[3], map4[1], map4[3], map4[4], map4[4], map4[3], map4[1]
]);

// Verify exact Hermitian self-orthogonality: G4 * Conjugate(G4)^T == 0
G4_conj := Matrix(F4, 14, 61, [x^2 : x in Eltseq(G4)]);
assert IsZero(G4 * Transpose(G4_conj));

C4 := LinearCode(G4);
assert Length(C4) eq 61 and Dimension(C4) eq 14;

// Hermitian dual C4^perp_H equals Euclidean dual of conjugate code
C4_hdual := Dual(LinearCode(G4_conj));
assert C4 subset C4_hdual;

wtC4 := MinimumWeight(C4);
dQ := MinimumWeight(C4_hdual);
printf "[[61, 33]]_2: F4-dim = %o, wt(C) = %o, wt(C^perp_H) = %o (expected pure d = 7)\n", Dimension(C4), wtC4, dQ;
assert wtC4 eq 28;
assert dQ eq 7;

// Construct Magma QuantumCode object directly
Q61 := QuantumCode(C4);
assert Length(Q61) eq 61 and Dimension(Q61) eq 33;
assert MinimumDistance(Q61) eq 7;
printf "ALL 4 WORLD RECORDS VERIFIED IN MAGMA.\n";

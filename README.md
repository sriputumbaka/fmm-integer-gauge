# Some fractional matrix multiplication schemes cannot be made integer by change of basis

A short proof, with exact witness values computed by two independent programs, that six known matrix
multiplication schemes with fractional coefficients are not equivalent to any scheme with integer
coefficients under the standard symmetries.

## Statement

Let a scheme be sum_t U_t (x) V_t (x) W_t with U_t in Q^{n x m}, V_t in Q^{m x p}, W_t in Q^{p x n}.
The "trivial symmetries" are: the sandwich action U -> X U Y^-1, V -> Y V Z^-1, W -> Z W X^-1
(X, Y, Z invertible), rescaling a product by (a, b, c) with abc = 1, and reordering products.

For indices s, t, u put a(s,t,u) = tr(U_s V_t W_u). Then:

- a(s,t,u) is unchanged by the sandwich action (the product U_s V_t W_u is conjugated by X);
- for permutations sigma, tau of a set S of products, I = prod_{s in S} a(s, sigma(s), tau(s)) is also
  unchanged by rescaling, because each product contributes each of its three scalars exactly once;
- if all coefficients are integers, every a(s,t,u), hence every I, is an integer.

An individual mixed trace a(s,t,u) with s, t, u not all equal is NOT invariant under rescaling (it picks
up a factor a_s b_t c_u); only the balanced products I(S, sigma, tau) above are. A single trace a(t,t,t)
is invariant. For the three schemes below whose witnesses are pair products, every single trace is an
integer (`src/all_invariants_check.py`), so the pair form is needed there.

So a non-integer value of some I proves that NO scheme equivalent under trivial symmetries
(over Q or any extension field) has integer coefficients. Full proof: `PROOF.md`.

## Witnesses (exact values, product numbers 1-based)

| Scheme | Witness | Value |
|---|---|---|
| 3x4x7, rank 63 (FMM catalogue tensor file; AlphaEvolve) | tr(U V W) of product 14 | 3/2 |
| 3x3x6, rank 40 (FMM catalogue tensor file; Smirnov) | tr(U V W) of product 1 | 3/2 |
| 3x3x8, rank 55 (FMM catalogue tensor file) | tr(U V W) of product 16 | 5/4 |
| 2x4x5, rank 32 (FMM catalogue tensor file; AlphaEvolve) | a(1,1,12) a(12,12,1) | 1/4 |
| 2x8x8, rank 96 (Orly, Dec 2026) | a(36,14,6) a(14,38,38) a(6,6,14) a(38,36,36) | 1/4 |
| 4x4x8, rank 95 (Perminov) | a(6,16,16) a(16,6,6) | -39/16 (single implementation only) |

The last row is marked "single implementation only" in the original result note. In this repository
both programs evaluate it and agree; see `VERIFY-OUTPUT.md`.

## What this does and does not show

- Shows: the route "change of basis + rescaling" is closed for these specific schemes.
- Tangent-space computation (`src/tangent.py`, rank mod 1000003): the 3x4x7:63 scheme has no deformations
  beyond trivial symmetries (kernel 198 = 198); 3x3x6:40 likewise (kernel 131, symmetry 132 with a
  1-dimensional stabiliser). So for those two, no integer scheme exists in a neighbourhood of the orbit:
  an integer scheme of that rank would have to be a different scheme, not a modification of the known one.
  (This rigidity statement rests on a rank computed modulo one prime: the kernel over Q can only be smaller
  or equal, so the conclusion "no extra deformations" is safe.) This computation is a single
  implementation.
- 2x4x5:32: the tangent-space bound (kernel 112, computed modulo one prime, which is an upper bound on the rational tangent dimension) exceeds the orbit dimension 107 by five. No deformation has been exhibited and nothing is claimed.
- 2x8x8:96: tangent dimension not yet computed.
- Does NOT show that the integer rank is higher than the rational rank for any shape.
- Prior art (found 29 Dec 2026): single, pair and triple traces of the per-product matrices are used for
  the same purpose by Moran, Schwartz and Yuan, arXiv:2602.13171 (Proposition 3; they treat 3x4x7:63,
  3x3x6:40, a 2x4x5:32 attributed to Hopcroft and Kerr, 2x4x4:26 and a complex 4x4x4:48), and in
  characteristic-polynomial form by Berger et al., J. Comput. Appl. Math. 406 (2022) 113941, Section 5.
  The mixed-index family I(S, sigma, tau) here is the extension of those invariants; the single-trace
  witnesses above are of the form already in that literature. Invariants of this trace type go back to
  de Groote (1978).

## Verify

Needs Python 3 with `sympy` and `numpy`. The schemes themselves are not included; the script reads them
from a clone of a public collection and checks their sha256 first.

    git clone https://github.com/dronperminov/FastMatrixMultiplication collection
    git -C collection checkout acc86862eef69fc63df4fdbf93be3dc3d5bf0b0c
    ./verify.sh collection

Steps 1 to 4 take a few seconds; step 5 (tangent dimensions) takes one to two minutes and can be skipped
with `SKIP_TANGENT=1`. Expected last line: `RESULT: ALL CHECKS PASSED`.

What the script does:

1. checks the sha256 of the seven input files;
2. `src/witness_matrix.py` (implementation A): `fractions.Fraction`, a(s,t,u) as the trace of a matrix
   product, validity of each scheme by accumulating the whole tensor;
3. `src/witness_index.py` (implementation B): separate parsers, `sympy` rationals, a(s,t,u) as an index
   sum, validity equation by equation;
4. compares the two outputs line by line; runs a negative control (a scheme with one coefficient changed
   must be reported invalid by both) and an integer control (Orly's integer 2x6x7:65 scheme: all single
   traces and all pair invariants are integers);
5. recomputes the three tangent dimensions quoted above.

`witnesses.txt` lists the witnesses; both programs read it.

## Sources and credit

Schemes (not included here):

| File in the collection | sha256 | Origin as recorded in the collection and our notes |
|---|---|---|
| `schemes/known/tensor/3x4x7_tensor.mpl` | `c2ae429b…25c7` | FMM catalogue; scheme by AlphaEvolve (Novikov et al., arXiv:2506.13131) |
| `schemes/known/tensor/3x3x6_tensor.mpl` | `3e79357c…23ab` | FMM catalogue; scheme by A. V. Smirnov (2013) |
| `schemes/known/tensor/3x3x8_tensor.mpl` | `732cd97a…e2eb` | FMM catalogue |
| `schemes/known/tensor/2x4x5_tensor.mpl` | `e03c7743…dd4b` | FMM catalogue; scheme by AlphaEvolve (Novikov et al., arXiv:2506.13131). arXiv:2602.13171 treats a 2x4x5:32 scheme attributed to Hopcroft and Kerr; whether it is this file is not established |
| `schemes/known/avivorly/2x8x8_m96_Q.json` | `ed5d78fe…0ca8` | A. Orly, https://github.com/avivorly/matmul-explicit-schemes |
| `schemes/results/Q/4x4x8_m95_Q.json` | `b0613373…ebc6` | A. Perminov |
| `schemes/known/avivorly/2x6x7_m65_Z.json` (control) | `3a1cc073…c413` | A. Orly, same repository |

Full hashes are in `verify.sh`.

- Collection: A. Perminov, https://github.com/dronperminov/FastMatrixMultiplication (MIT licence),
  and arXiv:2606.02480 (the citation that repository asks for).
- FMM catalogue: https://fmm.univ-lille.fr (maintained by A. Sedoglavic).
- Invariants of this trace type go back to H. F. de Groote, "On varieties of optimal algorithms for
  the computation of bilinear mappings" I-III, Theoretical Computer Science 7 (1978).

## Licence

MIT for the code and text in this repository (see `LICENSE`). Third-party schemes are not included.

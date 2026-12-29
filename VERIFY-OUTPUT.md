# Recorded output of `./verify.sh`

```
== 1. sha256 of the third-party input files
sha256 ok: schemes/known/tensor/3x4x7_tensor.mpl
sha256 ok: schemes/known/tensor/3x3x6_tensor.mpl
sha256 ok: schemes/known/tensor/3x3x8_tensor.mpl
sha256 ok: schemes/known/tensor/2x4x5_tensor.mpl
sha256 ok: schemes/known/avivorly/2x8x8_m96_Q.json
sha256 ok: schemes/results/Q/4x4x8_m95_Q.json
sha256 ok: schemes/known/avivorly/2x6x7_m65_Z.json
== 2. implementation A (Fractions, matrix products)
3x4x7 rank 63 | 3x4x7, 63 products | valid: yes | S=[13] sigma=[13] tau=[13] | value 3/2 | NOT an integer
3x3x6 rank 40 | 3x3x6, 40 products | valid: yes | S=[0] sigma=[0] tau=[0] | value 3/2 | NOT an integer
3x3x8 rank 55 | 3x3x8, 55 products | valid: yes | S=[15] sigma=[15] tau=[15] | value 5/4 | NOT an integer
2x4x5 rank 32 | 2x4x5, 32 products | valid: yes | S=[0, 11] sigma=[0, 11] tau=[11, 0] | value 1/4 | NOT an integer
2x8x8 rank 96 | 2x8x8, 96 products | valid: yes | S=[35, 13, 5, 37] sigma=[13, 37, 5, 35] tau=[5, 37, 13, 35] | value 1/4 | NOT an integer
4x4x8 rank 95 | 4x4x8, 95 products | valid: yes | S=[5, 15] sigma=[15, 5] tau=[15, 5] | value -39/16 | NOT an integer
self-test (one coefficient changed in memory) | valid: NO
control 2x6x7_m65_Z.json | integer coefficients | non-integer single traces 0 of 65 | non-integer a(s,s,t)a(t,t,s) 0 of 2080 | non-integer a(s,t,s)a(t,s,t) 0 of 2080
== 3. implementation B (sympy, index sums)
3x4x7 rank 63 | 3x4x7, 63 products | valid: yes | S=[13] sigma=[13] tau=[13] | value 3/2 | NOT an integer
3x3x6 rank 40 | 3x3x6, 40 products | valid: yes | S=[0] sigma=[0] tau=[0] | value 3/2 | NOT an integer
3x3x8 rank 55 | 3x3x8, 55 products | valid: yes | S=[15] sigma=[15] tau=[15] | value 5/4 | NOT an integer
2x4x5 rank 32 | 2x4x5, 32 products | valid: yes | S=[0, 11] sigma=[0, 11] tau=[11, 0] | value 1/4 | NOT an integer
2x8x8 rank 96 | 2x8x8, 96 products | valid: yes | S=[35, 13, 5, 37] sigma=[13, 37, 5, 35] tau=[5, 37, 13, 35] | value 1/4 | NOT an integer
4x4x8 rank 95 | 4x4x8, 95 products | valid: yes | S=[5, 15] sigma=[15, 5] tau=[15, 5] | value -39/16 | NOT an integer
self-test (one coefficient changed in memory) | valid: NO
== 4. comparison
A and B agree on every witness line
6 of 6 witnesses: scheme valid, value not an integer
negative control: both validity checks reject a changed scheme
integer control scheme: every tested invariant is an integer
== 5. tangent dimensions (single implementation, one prime; about 1-2 minutes)
2x4x5, 32 products: kernel of the Brent Jacobian mod 1000003 has dimension 112; trivial symmetries 107; difference 5
3x3x6, 40 products: kernel of the Brent Jacobian mod 1000003 has dimension 131; trivial symmetries 132; difference -1
3x4x7, 63 products: kernel of the Brent Jacobian mod 1000003 has dimension 198; trivial symmetries 198; difference 0
RESULT: ALL CHECKS PASSED
```

Toolchain of that run: Python 3.14.2, sympy 1.14.0, numpy 2.5.5.

# MIMO

Two transmit antennas, one receive antenna, two symbol periods. Alamouti
sends `s0` and `s1`, then `-conj(s1)` and `conj(s0)`. The combiner is

```text
s0_hat = conj(h1) y0 + h2 conj(y1)
s1_hat = conj(h2) y0 - h1 conj(y1)
```

On a silent channel both equal the originals times `|h1|^2 + |h2|^2`.

A square channel `y = H x` is inverted by pivoted LU for zero forcing.
For noise variance v, MMSE minimizes the augmented least-squares objective

```text
|| H x - y ||² + v ||x||² = || [H; sqrt(v) I] x - [y; 0] ||².
```

Factor the augmented matrix A with modified Gram-Schmidt, A=QR, project
b onto Q^H and solve the triangular system R x=Q^H b. This avoids forming
the Gram matrix H^H H, whose singular-value ratio squares that of H.
(The reference QR least-squares formulation is described in the
[LAPACK Users' Guide](https://www.netlib.org/lapack/lug/node27.html).)

Let e be the binary exponent of the largest component of H or sqrt(v),
and f the largest component exponent of y. Form the normalized inputs using
ldexp directly rather than computing 2^e or its reciprocal. The triangular
solution is x' = 2^(e-f) x, so restore the result by multiplying by 2^(f-e).
Separate scales also avoid enclosing a tiny channel in the observation's
scale. ZF uses the same approach. The native tests compare two independent
right-hand sides against diagonal scalar ridge solutions at exponents
-512, 0 and +512; a rectangular rank-deficient example has a positive
regularizer and a closed-form solution. This is not a rank-revealing SVD:
the existing relative-to-normalized-input numerical rank limits remain,
and an unresolved augmented solve reports failure rather than silently
dropping a positive noise variance.

The sphere search is depth-first over BPSK symbols in the QR domain. It is
checked against the four-point brute force on random 2 by 2 channels, noiseless,
where both must return the transmitted vector.

# Numerics and Eb/N0

## Complex noise

A symbol has energy `Es = E[|s|^2]`. The constellations in this laboratory
are normalized so that energy is 1. A complex noise sample has independent
real and imaginary parts, each of variance `sigma^2`. The total noise
variance is `N0 = 2 sigma^2` when one symbol occupies one sample.

`bitsPerSymbol` is the number of coded bits on the symbol. `codeRate` is the
nominal ratio of information bits to coded bits. Then

```text
Eb = Es / (bitsPerSymbol * codeRate)
N0 = Eb / (Eb/N0)
sigma = sqrt(N0 / 2)
```

`noiseSigma` in `quartz.units` is that formula. At 0 dB, BPSK, rate 1, it
returns `sqrt(1/2)`.

The coherent BPSK bit error rate is

```text
Pb = (1/2) erfc(sqrt(Eb/N0))
```

At 0 dB that is about `0.07865`. The ideal trial and the experiment executor
both have to land inside a Poisson band around that count. The band is wide
on purpose: it catches a 3 dB mistake and does not flap on a legal seed.

## Rayleigh

A unit-power complex coefficient `h` multiplies the symbol. The receiver
knows `h` and forms `Re(y conj(h))`, or equivalently divides `y conj(h)` by
`|h|^2` before a nearest-neighbor demap. The average error rate is

```text
Pb = (1/2) (1 - sqrt(g / (1 + g)))
```

with `g = Eb/N0`. At 0 dB that is about `0.1464`.

## QPSK

Gray QPSK is two independent BPSK rails. Each rail carries half the symbol
energy, and the noise formula is called with two bits per symbol. The bit
error rate matches BPSK. The points are `(±1, ±1) / sqrt(2)`.

## 16-QAM

The Gray bit-error approximation used in the theory table is

```text
Pb = (3/8) erfc(sqrt((2/5) Eb/N0))
```

It is an approximation. The executor's hard demap is exact nearest neighbor.
Do not treat a small gap between them as a bug in the demapper.

## Raised cosine

The square-root raised cosine is normalized to unit energy. Convolving it
with itself, which is what the matched filter does, puts a 1 on the center
tap. Other symbol instants are small. An 8-symbol span truncates the tails,
so those instants are not a mathematical zero. The silent QPSK loopback still
recovers every label, because the residual is far inside a decision region.

## Fixed point

`Fixed!15` keeps a 32-bit word with 15 fraction bits. Multiplication rounds
half away from zero and saturates. Packed Q15 is a separate `short` with the
range of a 16-bit sample. The wide word is the working format.

## Matrices

`double.init` is NaN. A new matrix is filled with zeros before anyone writes
it. LU uses partial pivoting. Cholesky is the Hermitian factor used by MMSE.
Modified Gram-Schmidt is the QR used by the sphere decoder. The Frobenius
condition number of the identity of size n is n, because both the matrix and
its inverse have Frobenius norm `sqrt(n)`.

## Hashes

SHA-256 is checked against the empty string, `abc`, and the long FIPS vector.
FNV-1a 64 of the byte `a` is locked to `0xaf63dc4c8601ec8c`. CRC-32 of
`123456789` is `0xCBF43926`.

## Exponent-scaled complex division

For finite a+ib and nonzero c+id, the direct quotient is
`(ac+bd + i(bc-ad))/(c²+d²)`. Squaring the original denominator or forming
the original products can overflow or underflow even when both quotient
components are representable.

The D implementation represents each product as a bounded significand
times a power of two. It aligns the two product exponents for each
numerator component independently and sums their scaled significands.
For the denominator it uses the larger component's exponent K:
`D = (c 2^-K)² + (d 2^-K)²`. Thus D is bounded and positive. If a
numerator's aligned exponent is E, that quotient component is
`ldexp(numerator / D, E - 2K)`. Scaling is delegated to
[Phobos frexp/ldexp](https://dlang.org/phobos/std_math_exponential.html).
An exactly cancelled Cartesian numerator is returned without exponent restoration, retaining its zero value. The native dyadic controls include finite quotients at independent extreme exponents, real/imaginary cancellation and zero numerators for both double and float.

Purely real or imaginary denominators use direct scalar division;
zero and nonfinite operand behavior remains on the previous arithmetic
path. The finite method avoids premature products at the original
exponent, not rounding error or mathematically unrepresentable results.

The native controls compare scale-invariant literal quotients for float
and double over many decades, and both very large and very small finite
mixed-scale ratios. An independent known-symbol zero-forcing experiment
also exercises the LU solve with a common-scale large complex channel.
This change does not make normal-equation MMSE or the LU absolute rank
threshold scale-invariant, and no throughput improvement is claimed.


### Scale-invariant error vector magnitude

For the overlapping prefix of \(n\) complex samples, EVM is \(\lVert y-r\rVert_2/\lVert r\rVert_2\), with the existing unnormalized RMS fallback \(\lVert y-r\rVert_2/\sqrt{n}\) when every reference component is zero. The complex norm is a sum of both real and imaginary component squares, not an average of per-symbol relative errors. The implementation maintains independent pairs \((S,Q)\) such that a norm is represented by \(S\sqrt{Q}\), rescaling old squared contributions when the largest component scale grows. If the subtraction of two finite opposite-sign components overflows, it is represented by a finite base and a bounded multiplier, not an infinite squared error. Final division combines the mantissas of the two scales and the square-root factor before restoring the exponent; neither the raw energy nor the raw norm need be representable. Empty overlap and the previous IEEE behavior on nonfinite data are preserved, not treated as evidence of valid alignment. The native checks include the same relative complex error across tiny, subnormal and huge scales, a finite quotient of an overflowing subtraction, and the large/small zero-reference RMS case.

- [Log-domain automatic gain control](agc-log-update.md): bounded multiplicative recovery and native dynamic-range controls.


## Complex LMS cancellation and gradient integrity

For delay-line values `x_i` and complex taps `w_i`, the adaptive
filter computes `y = sum(w_i x_i)` and updates each tap by
`w_i <- w_i + mu conj(x_i) (d - y)`. A rounded-away residual in
the dot product can therefore become a false training gradient, even for
a perfectly matched desired symbol. Preserve the existing tap order, and
accumulate the real and imaginary product components with independent
Neumaier residuals; each already-rounded complex product enters once,
with constant additional state and O(T) work for T taps.

The native regression permutes all six orders of the exact terms
((10^{16},-10^{16}), (1,2), (-10^{16},10^{16})). Their mathematical
sum is ((1,2)); matched training must return that symbol and leave every
tap unchanged. The ordinary noiseless equalizer test still exercises
nonzero adaptation. This is a summation correction, not a guarantee
against product overflow, arbitrary filter instability, or convergence
for all learning rates.


### Exponent-scaled gradient

The LMS update is a three-factor expression: a complex product and
real learning rate, not a standalone complex product. For finite
operands, compute each of its two Cartesian sums through independent
binary-significand products and their aligned common exponent. Decompose
the rate as a significand and exponent, multiply the bounded Cartesian
sum by that significand, and restore the sum of exponents once using
`ldexp`. This reuses the complex quotient's product-alignment primitive
without changing the normal scale of the filter output. Finite zero
learning rate contributes a zero gradient; nonfinite operands retain the
prior IEEE arithmetic. The routine does not prevent a mathematically
unrepresentable increment or overflow in adding it to an existing tap.

The native adaptive-path test uses exact powers of two: two factors
2^700 times 2^-1000 must contribute 2^400, while two factors 2^-700
times 2^1000 contribute 2^-400. Mixed Cartesian terms, cancellation,
zero rate and an ordinary exact update are also tested. Previously six
of these seven controls failed. Float controls independently exercise
the generic routine; the ordinary LMS loopback remains unchanged in
scope. No universal convergence or throughput claim is made.

## Principal complex square root

For finite z = x + iy, scale by s = max(|x|, |y|). The larger component is sqrt(s) sqrt((hypot(|x|/s, |y|/s) + |x|/s)/2). The other component follows from 2uv = y, rather than subtracting nearly equal magnitude and real terms. Positive x chooses the real component large; negative x chooses the signed imaginary component large. A signed imaginary zero selects the side of the negative real branch cut. The calculation avoids forming either the physical magnitude or its potentially overflowing sum with |x|, and avoids halving the smallest physical subnormal before the root. Finite inputs retain representable components subject to rounding; nonfinite behavior remains unchanged. Eight native controls previously failed, including exact dyadic components in both half-planes, largest finite diagonals, minimum subnormal, signed cut and float.

### Negative integer complex powers

Invert the finite base before exponentiation by squaring instead of building an overflowing positive power and reciprocating it. Widen the signed exponent before negation so `int.min` is defined. The loop costs O(log |n|) complex multiplications and skips the unused final square. Exact dyadic controls cover real and imaginary axes, normal and subnormal float/double boundaries, and the ±1/±i cycle at the signed limit. This does not claim correctly rounded general complex powers or representability outside the scalar range.

### Complex logarithm at scalar range limits

For a finite nonzero Cartesian value, let s=max(|re|,|im|), t=min(|re|,|im|)/s. Then log|z| = log(s)+log1p(t²)/2. The ratio is bounded before squaring and the logarithm never requires the rounded physical magnitude. The phase uses the existing atan2 branch. Native controls use analytic diagonal magnitudes at both scalar exponent limits and the signed branch cut; no general correctly-rounded log modulus is claimed.

### Cartesian exponential at scalar magnitude limits

For finite inputs near the scalar exponent boundaries, form h=exp(re/2), then evaluate (h cos(im))h and (h sin(im))h. This avoids rounding the scalar magnitude to infinity or to a subnormal multiple before the Cartesian projection; ordinary finite inputs retain the existing direct path. Independent tests use finite projections of a magnitude greater than the format maximum and analytic 2.4-subnormal-unit diagonal magnitudes in both scalar formats. This does not imply arbitrary extended-range or correctly rounded complex exponentials.

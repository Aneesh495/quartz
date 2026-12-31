# Butterworth low-pass section construction

The API takes a positive filter order N and a digital cutoff f_c in cycles per sample, strictly between 0 and 0.5. The section cascade has exactly N poles (not the next even order).

The normalized analog poles lie on the left half of the unit circle. Conjugate pairs give second-order denominators with Q = 1/(2 cos θ), where θ = π(k+1/2)/N for even N and θ = π(k+1)/N for odd N. Odd orders also have one real pole at -1. With K = tan(π f_c), the bilinear transform maps this real pole into the first-order section:

    H(z) = K(1+z^-1) / ((1+K)+(K-1)z^-1)

The existing biquad cookbook already includes bilinear cutoff prewarping. The cascade has unity DC gain and squared response

    |H(f)|² = 1 / (1 + [tan(πf)/tan(πf_c)]^(2N)).

The native regression evaluates the complex rational response directly from the implemented coefficients at 96 combinations of odd/even order, cutoff and frequency, including near Nyquist. It separately checks the odd-order section count and zero second-order coefficients of the real pole. This is frequency-response evidence, not a claim about fixed-point quantization or arbitrarily high orders. The cascade costs O(N) work and state per sample. Extreme cutoff and very large order remain subject to binary64 conditioning.

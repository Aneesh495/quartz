# Stable ideal channel asymptotes

For complex-baseband AWGN, capacity in bits per symbol is
C(g)=log(1+g)/log(2). Computing log(1+g) directly discards g below the
unit roundoff; log1p retains the small positive capacity. Its inverse
energy-per-bit ratio is (exp(R log(2))-1)/R. Near zero, the expansion
is log(2)(1+x/2+x²/6+...), x=R log(2), with limiting value log(2)
(or -1.59 dB). For large positive x, computing exp(x) before dividing
can overflow while the final ratio is finite. In that regime the
subtracted 1 is below representable precision and
exp(x-log(R)) avoids that intermediate overflow.

The coherent Rayleigh BPSK average bit error probability
P=(1-sqrt(g/(1+g)))/2 is equivalently
P=1/[2(1+g)(1+sqrt(g/(1+g)))]. The latter avoids subtracting nearly
equal values, giving P≈1/(4g) at high SNR; positive infinite SNR
has the zero limiting probability.

The ideal curves assume the documented channel definitions, not measured
modem performance. Native tests include low-SNR positivity, low-rate
inverse limit, a positive high-SNR tail, a representable high-rate ratio
whose numerator alone overflows, and capacity round trips. Zero or
negative rate retains the existing API sentinel of zero.

# Discrete spectral endpoint and bin conventions

The windowed periodogram returns the unnormalized squared magnitude of the DFT,
one value per input sample. It is not a density estimate normalized by sample
rate or window energy. Power-of-two inputs retain the in-place radix-2 path;
other lengths use the existing Bluestein transform. For a real input, conjugate
symmetry means the unique nonnegative bins are k=0 through floor(N/2), inclusive.
For even N, the last bin is the unique Nyquist frequency. For odd N there is no
exact Nyquist bin. Peak selection examines this domain, including the final bin.

For the Goertzel recurrence s[n] = x[n] + 2 cos(w)s[n-1] - s[n-2], its terminal
power equals (s1 - cos(w)s2)^2 + (sin(w)s2)^2. This form avoids subtracting
three large squared terms and is nonnegative in finite arithmetic. At w=0
and, for even N, w=pi, the exact transform reduces to sum(x[n]) or
sum((-1)^n x[n]); compensated accumulation avoids the quadratic resonator
state. Negative and oversized integer bin indices are reduced modulo N.
Interior recurrence roundoff and overflow for extreme input remain possible;
no unconditional numerical accuracy claim is made.

The endpoint test uses 100,000 exact dyadic samples, whose analytic DC
or alternating sum is 12,500 and squared magnitude is 156,250,000.
The periodogram test uses 64 alternating samples and a 63-sample windowed
tone, comparing every bin against the literal naive DFT. The tests establish
the reported numerical cases, not a radio measurement or benchmark speed.


### Difference-state Goertzel near repeated roots

For a real block, bin k and N-k have the same power. Let w be the
folded angle in [0, pi/2]; if the original frequency is closer to pi,
modulate the input by (-1)^i. This preserves power even for odd block
lengths: evaluating the modulated stream at pi-w conjugates the original
DFT. Compute the small folded angle from the exact integer distance
N-2k, rather than subtracting two nearly equal floating-point angles.

The usual recurrence is s_i=x_i+2cos(w)s_(i-1)-s_(i-2). Near zero its
characteristic roots approach +1; rounding 2cos(w) loses the small
quantity controlling their separation. Write d_i=s_i-s_(i-1). Then

    delta = -4 sin(w/2)^2
    d_i = d_(i-1) + x_i + delta*s_(i-1)
    s_i = s_(i-1) + d_i
    re = d_i - delta*s_(i-1)/2
    im = sin(w)*s_(i-1)

This preserves the small coefficient directly and avoids subtracting two
large nearly equal recurrence states at the terminal projection. The
middle band retains the conventional recurrence, while DC and even-length
Nyquist retain their exact real-sum paths. The branch point pi/4 is a
conservative endpoint region, not an optimality or universal error bound.
Both recurrences are O(N) time and O(1) extra space; no speedup is claimed.

The analytical two-impulse control x[0]=1, x[N/4]=-1, N divisible by 4,
has bin power |1-exp(-i*pi*k/2)|^2 in {0,2,4}. On N=100,000 and 200,000,
the old recurrence failed 12 of 14 controls at 1e-10 absolute tolerance,
with maximum error about 4.184e-8. Dense ordinary-scale inputs with odd
and even lengths are cross-checked against a literal direct DFT, including
negative bin aliases. These controls constrain the actual native detector,
not general relative accuracy of arbitrary signals or all block sizes.

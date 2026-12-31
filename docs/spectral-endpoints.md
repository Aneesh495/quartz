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

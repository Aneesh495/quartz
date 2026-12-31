# Floating-input CIC realization

For decimation factor R, differential delay M and stage count N,
the high-rate transfer function of the classical cascaded integrator/combs
is

```
H(z) = [(1 - z^(-R M)) / (1 - z^(-1))]^N
     = [1 + z^-1 + ... + z^(-(R M - 1))]^N.
```

The second form is a cascade of N finite moving-sum windows of width R M.
The decimator emits after every Rth input, preserving the original phase
(initial samples before the stream are zero). Its DC gain is (R M)^N.
An explicit window also means the differential delay is not accidentally
reduced to one.

For the floating API, evaluating the moving sums avoids the unbounded
states of a floating integrator cascade. Each step removes the outgoing
sample, inserts the new sample, and updates a compensated sum; on a full
traversal of the ring the sum is rebuilt from the stored samples. The
rebuild limits accumulated arithmetic history. It is not a guarantee
against overflow, nonfinite input, or arbitrary ill-conditioned sums.

This realization uses O(N R M) sample storage rather than the classical
O(N M) low-rate comb storage, while each input takes amortized O(N) work.
It trades storage and extra arithmetic for preservation of fractional
samples and bounded state. No runtime speedup is claimed. A fixed-width
modular integer CIC is a separate representation appropriate for integer
ADC samples with an explicit bit-growth contract; silently converting
double input to integers would change this API.

Native tests compare impulse responses for 27 N/R/M combinations against
an independently constructed literal boxcar-convolution kernel and a
100,000-sample high-DC dyadic stream against a direct finite convolution.
These controls distinguish differential delay from numerical cancellation.

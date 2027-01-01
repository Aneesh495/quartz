# Range-stable peak-to-average power

For complex samples x_i, let s be the maximum absolute real or imaginary
component. If s is zero the waveform is identically zero; otherwise
PAPR = max_i |x_i/s|^2 / mean_i |x_i/s|^2. The common factor s^2 cancels,
so it does not need to be represented. Every normalized power is at most
two, and at least one is at least one. The two scans take O(n) arithmetic
and O(1) auxiliary storage. This is a dimensionless waveform measurement,
not an RF hardware backoff or a measured link claim.

The native controls use known powers 2,1,0,1/2 with a ratio 16/7 across
ordinary, very small, huge and subnormal scales. Constant-modulus and
single-spike controls separately give 0 dB and 10 log10(n). Existing
nonfinite and zero-input conventions are retained; no finite score is
invented for nonfinite input.

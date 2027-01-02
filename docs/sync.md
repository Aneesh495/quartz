# Synchronization

Preamble search slides a known pattern across the capture and keeps the lag
with the largest correlation energy. A pattern parked at sample 7 peaks at
sample 7, including after a small perturbation of the first chip.

The phase-locked loop multiplies the input by the conjugate of an NCO. The
imaginary part of that product is the phase error. The loop filter is a
proportional term plus an integral. The integral is initialized to zero.
A fresh `double` field in D would otherwise be NaN, and the frequency would
become NaN on the first update.

The lock test starts the NCO on the tone's frequency with a phase offset of
0.05 cycles. After the transient, the average real part of the derotated
sample is positive and away from zero. That is phase lock. It is not a claim
about acquiring a large frequency offset from a cold start.

## Shape-based acquisition under amplitude variation

`findPreamble` remains the raw matched-filter peak (appropriate when the
signal and noise amplitudes are controlled). `findNormalizedPreamble`
offers a distinct, explicitly thresholded detector:
`rho(i) = |sum x[i+k] conj(p[k])|^2 / (sum |x[i+k]|^2 sum |p[k]|^2)`.
By Cauchy–Schwarz, the squared coherence lies in [0,1], attaining one
for a nonzero complex scalar multiple of the pattern. Local component
scales cancel algebraically before products are formed; this preserves
the statistic through large gain changes without overflow or underflow.
Zero-energy windows never qualify. Ties retain the first maximum.
The direct implementation costs O((N-M+1)M) work and O(M) storage.

A 100-unit isolated pulse outranks a weakened six-chip match under raw
correlation; normalized acquisition selects the actual match and rejects
a pulse-only capture at threshold 0.8. A direct real/arithmetic oracle
compares all lag scores for three gain settings and a complex pattern.
The threshold is illustrative, not a calibrated false-alarm probability:
short patterns or very low energy noise can still correlate by chance.
A production detector should select its threshold and signal-presence
gate from the target channel and false-alarm budget.

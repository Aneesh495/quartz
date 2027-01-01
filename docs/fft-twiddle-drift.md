# Bounded twiddle recurrence in the radix-2 FFT

At a stage of length L, the butterfly multiplier is exp(±2πij/L).
Multiplying the previous twiddle by a rounded primitive root costs one
complex multiply, but each step incorporates phase and magnitude error.
Long chains can accumulate appreciable roundoff even for an exactly
represented unit impulse.

Every 256 steps the implementation now evaluates the twiddle from its
bounded phase. The recurrence between anchors is unchanged; the transform
still has O(N log N) operations, with at most one direct sin/cos pair per
256 butterfly positions in sufficiently long stages. This also benefits
the shared radix-2 convolution subroutine used by Bluestein. We do not
claim a throughput improvement or an absolute universal error bound.

An independent oracle uses the displaced impulse DFT, evaluating its
integer phase k*t modulo N before converting to floating point. For N =
262144, the old forward implementation had maximum complex error
3.57463744527e-12 in the last-sample impulse. The native regression checks
both forward and inverse conventions at two displacements, scaling the
normalized inverse result back to unit magnitude, with a 2e-12 tolerance.
Existing direct DFT, inverse round-trip, and prime-length controls remain.

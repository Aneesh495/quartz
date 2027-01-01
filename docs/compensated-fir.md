# Signed FIR and convolution accumulation

A linear filter is a signed dot product. When a small term is added between large opposing terms, ordinary sequential double addition can round the small term away before cancellation. The concrete native test sums the exactly representable terms 10^16, 1 and -10^16; the mathematical result is 1 in every permutation. The previous streaming FIR returned zero for one ordering.

The accumulator maintains a running sum S and a compensation C. For the new term x, let t = fl(S+x). The lost low part is approximately (S-t)+x when |S|≥|x|, or (x-t)+S otherwise. Accumulate that low part in C, then return S+C. This is the Neumaier variant of compensated summation, which handles an incoming term larger than the current partial sum. The streaming FIR uses constant extra state per output; the real and complex batch convolutions evaluate each output's contributing interval in ascending input order, retaining independent accumulators for the real and imaginary components. Empty inputs and fixed-point FIR behavior are unchanged.

Complexity remains O(T) per streaming output for T taps and O(NM) total for direct convolution of N and M samples. No extra correction array is needed. Compensation improves signed cancellation of representable products; it is not exact multiplication, cannot recover a rounded-away input, and does not guarantee representability if an intermediate product or partial sum overflows.

The permanent native tests exercise all six permutations of the literal signed terms across streaming FIR, real convolution, and both complex components. Existing impulse, fixed-point and small complex controls stay in the suite.

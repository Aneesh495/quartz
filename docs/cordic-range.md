# Circular CORDIC input range and vector scaling

The 24 rotation steps span a signed angular range bounded by
the sum of arctan(2^-k), approximately 1.743 radians. A bare principal
interval reduction to [-pi, pi] leaves a quadrant outside that convergence
range. Normalize by one remainder modulo 2*pi, then subtract or add pi
when needed; in that opposite half-plane multiply both computed components
by -1. The residual angle is in [-pi/2, pi/2]. Gain compensation is still
the reciprocal product of sqrt(1+2^-2k); the elementary CORDIC iterations
are unchanged.

A binary64 turn constant accumulates range-reduction error for enormous
angles. This implementation explicitly supports finite |theta| <= 1e8
radians, for which turn-constant error remains small compared with the
24-step angular residual. Larger/nonfinite angles are rejected rather
than loop forever or return an apparently accurate result from a bad
remainder. It is not a correctly-rounded general-purpose trigonometric
library.

Vectoring is homogeneous: divide both finite components by
max(|x|,|y|) before the elementary steps. The shift/add sequence then
operates on bounded numbers even near the floating-point extremes.
The zero vector has no direction and is rejected; exact axis results
preserve the sign of zero on the branch cut.

Native regressions compare all quadrants, several turns, large supported
angles and magnitude scales up to 1e308 against independent library
sin/cos/atan2 controls. The 5e-7 tolerance accounts for algorithm truncation
and finite range reduction, not a claim of correct rounding.

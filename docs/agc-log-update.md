# Log-domain automatic gain control

For input sample `x`, target power `T > 0`, and current positive gain
`g`, Quartz returns `y = g*x` before updating gain. The equilibrium
for a constant-modulus observation is `g* = sqrt(T)/|x|`.
The original unbounded power-error Euler law
`g_next = g + alpha*(T - |g*x|^2)*g` could overshoot below zero even
with a finite observation and positive gain; the subsequent clamp hid
that overshoot and delayed recovery.

Let `u = log(g)` and `u* = 0.5*log(T) - log(|x|)`, projected onto
the permitted interval `[log(1e-6), log(1e6)]`. The update
`u_next = u + alpha*(u* - u)` is a contraction for `0 < alpha <= 1`:
the constant-input log-gain error is multiplied by `1-alpha`.
No overshoot occurs in exact arithmetic, and the clipped target
makes unattainable amplitudes converge to a finite bound.
A zero update rate freezes gain; silence targets the upper bound.
Invalid target, adaptation coefficient, or gain configuration is rejected.
A nonfinite observation is returned using the current gain but cannot
alter that gain. An unrepresentable output product is still unrepresentable;
this is not a limiter or a claim about clipping.

To avoid forming squared magnitudes in the physical exponent range, use
`s = max(|Re(x)|, |Im(x)|)` and
`log(|x|) = log(s) + 0.5*log((Re(x)/s)^2 + (Im(x)/s)^2)`.
For nonzero finite input, the sum of squared normalized components is in
[1,2]. Thus even very large or subnormal input amplitudes need not produce
a nonfinite power estimate. The loop is constant-space, constant work per
sample; it introduces transcendental operations, so no throughput gain is
claimed.

Log/envelope detector and gain-control tradeoffs are discussed in
[Design and implementation of a new digital automatic gain control (2016)](https://doi.org/10.1049/el.2016.1398).
Quartz uses the explicit one-pole update derived above, not a reproduction
of that paper's circuit.

Native D unittests verify monotone recovery, the log contraction, target-power
scaling, finite gain under extreme amplitudes, recovery from an unattainable
quiet signal, nonfinite-sample state preservation, zero adaptation, and the
invalid-configuration contract. The old law produced a first gain of 1e-6
from 100, a 20-sample recovery gain of 0.00332526, and NaN after a NaN
observation. These are synthetic loop probes, not measured radio performance.

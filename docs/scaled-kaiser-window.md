# Scaled Kaiser window evaluation

The Kaiser coefficient at normalized radius \(r\in[-1,1]\) is the ratio of modified Bessel functions \(I_0(\beta\sqrt{1-r^2})/I_0(\beta)\). Independently computing the unscaled numerator and denominator is unsafe: a fixed power-series cutoff truncates large arguments before convergence, and both functions eventually overflow even though their ratio lies in [0,1].

For small arguments, evaluate the positive series for \(I_0\) and multiply by \(e^{-x}\). Above 50, compute the exponentially scaled asymptotic series:

\[
I_{0e}(x)\sim\frac{1}{\sqrt{2\pi x}}\left(1+\frac{1}{8x}+\frac{9}{128x^2}+\cdots\right),\qquad
\frac{a_k}{a_{k-1}}=\frac{(2k-1)^2}{8kx}.
\]

Stop when another term is below working precision or ceases decreasing; do not form \(2\pi x\) directly. The unscaled public helper uses \(\exp(x+\log I_{0e}(x))\), so a representable result is not prematurely lost merely because \(e^x\) is too large.

Let \(u=\sqrt{1-r^2}\). The ratio is evaluated as \(\exp(\log(I_{0e}(\beta u)/I_{0e}(\beta))-\delta)\), using \(\delta=\beta r^2/(1+u)\) to avoid subtracting nearly equal radii. Combining the logarithms before exponentiation also retains representable subnormal tails.

The native regression compares directly against composite Simpson quadrature of \(I_{0e}(x)=\pi^{-1}\int_0^\pi e^{x(\cos t-1)}dt\), at beta 50, 200, 700, 746 and 1000. The test-only baseline failed the independent ratio comparison. Controls cover both ends, near-center samples, reflection/negative-beta symmetry, exactly unit center, finite [0,1] coefficients, and underflow where the reference vanishes. This is a bounded floating-point check of the actual FIR window primitive, not a claim of exact arbitrary-precision Bessel evaluation.

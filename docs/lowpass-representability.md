# Representable lowpass sections

The digital biquad uses the bilinear cookbook with cutoff in cycles per sample
and positive finite Q. The numerator identity
( (1-cos(2\pi f))/2=\sin^2(\pi f) ) avoids cancellation when the cutoff
is small. The transposed direct-form II recurrence, however, still stores
normalized denominator coefficients in binary64. An arbitrarily small
cutoff (or one arbitrarily close to Nyquist) can round a pole onto the
unit circle or destroy the DC denominator.

A section is accepted only when the represented second-order denominator
(1+a_1z^{-1}+a_2z^{-2}) satisfies the strict real Jury inequalities
(1+a_1+a_2>0), (1-a_1+a_2>0), and (-1<a_2<1).
The first-order section is covered by the same conditions with (a_2=0).
The represented numerator must be positive and finite and its DC sum must
agree with the represented denominator to relative tolerance 1e-4. This
is a deliberate coefficient-representation gate, not a claim of universal
frequency-response or long-run state accuracy near either limit. Unsupported
cutoff/Q combinations return an explicit exception rather than an apparently
valid zero-output or marginally unstable cascade. Very narrow filters may
need a different realization or a multirate design.

The native module tests compare the half-angle numerator against the
bilinear formula at five cutoffs, direct-form DC agreement, pole
inequalities, invalid Q and cutoff, and positive but unrepresentable
cutoffs in both first- and second-order sections. The existing analog
Butterworth prototype response comparisons continue to cover orders 1-8.

module quartz.sync.preamble;

import quartz.math.complex : Complex;

// Sliding correlation against a known preamble. The peak index is the first
// sample of the match. A delayed copy of the preamble, with a few leading
// zeros, has to peak at that delay even when a little noise is added.

@safe:

struct PreambleHit {
    int index;
    double power;
}

PreambleHit findPreamble(const(Complex!double)[] samples, const(Complex!double)[] pattern) {
    PreambleHit best;
    best.index = -1;
    best.power = -1;
    if (pattern.length == 0 || samples.length < pattern.length) {
        return best;
    }
    foreach (i; 0 .. samples.length - pattern.length + 1) {
        Complex!double acc = Complex!double(0, 0);
        foreach (k, p; pattern) {
            acc = acc + samples[i + k] * p.conj();
        }
        double power = acc.mag2();
        if (power > best.power) {
            best.power = power;
            best.index = cast(int) i;
        }
    }
    return best;
}

unittest {
    Complex!double[] pattern = [
        Complex!double(1, 0), Complex!double(1, 0),
        Complex!double(-1, 0), Complex!double(1, 0),
        Complex!double(-1, 0), Complex!double(-1, 0)
    ];
    auto samples = new Complex!double[](20);
    foreach (ref s; samples) {
        s = Complex!double(0, 0);
    }
    foreach (k, p; pattern) {
        samples[7 + k] = p;
    }
    auto hit = findPreamble(samples, pattern);
    assert(hit.index == 7);
    samples[7] = samples[7] + Complex!double(0.1, -0.05);
    auto noisy = findPreamble(samples, pattern);
    assert(noisy.index == 7);
}

// Squared normalized complex correlation. Unlike raw energy, coherence
// measures shape rather than capture amplitude. A caller chooses the
// minimum acceptable coherence; zero-energy windows are never detections.
struct NormalizedPreambleHit {
    int index = -1;
    double coherence = 0;
}

NormalizedPreambleHit findNormalizedPreamble(
    const(Complex!double)[] samples, const(Complex!double)[] pattern,
    double minimumCoherence
) {
    import quartz.error : QuartzError;
    import std.math : fabs, isFinite;
    import std.algorithm.comparison : min, max;
    alias C = Complex!double;
    if (!isFinite(minimumCoherence) || minimumCoherence < 0 || minimumCoherence > 1)
        throw new QuartzError("preamble coherence threshold must be in [0, 1]");
    NormalizedPreambleHit best;
    if (pattern.length == 0 || samples.length < pattern.length)
        return best;
    if (samples.length - pattern.length > int.max)
        throw new QuartzError("preamble index exceeds int range");
    double patternScale = 0;
    foreach (p; pattern) {
        if (!isFinite(p.re) || !isFinite(p.im))
            throw new QuartzError("nonfinite preamble pattern");
        patternScale=max(patternScale, max(fabs(p.re), fabs(p.im)));
    }
    foreach (x; samples)
        if (!isFinite(x.re) || !isFinite(x.im))
            throw new QuartzError("nonfinite preamble capture");
    if (patternScale == 0) return best;

    auto normalized = new C[](pattern.length);
    double patternEnergy = 0;
    foreach (k,p;pattern) {
        normalized[k] = C(p.re/patternScale, -p.im/patternScale);
        patternEnergy += normalized[k].mag2();
    }
    foreach (i; 0 .. samples.length-pattern.length+1) {
        double scale = 0;
        foreach (x; samples[i..i+pattern.length])
            scale=max(scale,max(fabs(x.re),fabs(x.im)));
        if (scale == 0) continue;
        C dot = C(0,0);
        double energy = 0;
        foreach (k,p; normalized) {
            auto x=C(samples[i+k].re/scale,samples[i+k].im/scale);
            dot=dot+x*p;
            energy+=x.mag2();
        }
        double score=min(1.0, dot.mag2()/energy/patternEnergy);
        if (score >= minimumCoherence && (best.index < 0 || score > best.coherence)) {
            best.index=cast(int)i;
            best.coherence=score;
        }
    }
    return best;
}

unittest {
    import std.math : fabs;
    // The strong impulsive interferer has larger raw correlation energy
    // than the complete preamble, but cannot match its six-chip shape.
    alias C = Complex!double;
    C[] pattern = [C(1,0), C(1,0), C(-1,0), C(1,0), C(-1,0), C(-1,0)];
    auto capture = new C[](40);
    capture[4] = C(100,0);
    foreach (k, p; pattern) capture[21+k] = p * C(0.2, -0.3);
    assert(findPreamble(capture, pattern).index != 21);
    auto hit = findNormalizedPreamble(capture, pattern, 0.8);
    assert(hit.index == 21 && fabs(hit.coherence - 1) < 1e-12);
    // A sliding-window independent real dot-product oracle checks each
    // lag, including arbitrary phase/gain, noise, and a nonunit pattern.
    C[] complexPattern = [C(1,2), C(-3,1), C(2,-1), C(-1,-2)];
    foreach (gain; [0.125, 1.0, 42.0]) {
        auto input = new C[](37);
        foreach (i, ref v; input)
            v = C((cast(int)(i % 7)-3)*0.013, (cast(int)(i % 5)-2)*0.017);
        foreach (i, p; complexPattern) input[13+i] = p * C(gain, -gain*0.35);
        input[13] = input[13] + C(gain*0.01, 0);
        int best = -1;
        double bestScore = -1;
        foreach (i; 0 .. input.length-complexPattern.length+1) {
            double re=0, im=0, ex=0, ep=0;
            foreach (k, p; complexPattern) {
                auto x = input[i+k];
                re += x.re*p.re+x.im*p.im;
                im += x.im*p.re-x.re*p.im;
                ex += x.re*x.re+x.im*x.im;
                ep += p.re*p.re+p.im*p.im;
            }
            const score = (re*re+im*im)/(ex*ep);
            if (score > bestScore) { bestScore=score; best=cast(int)i; }
        }
        auto result = findNormalizedPreamble(input, complexPattern, 0.8);
        assert(best == 13 && result.index == best);
        assert(fabs(result.coherence-bestScore) < 1e-12);
    }
    assert(findNormalizedPreamble(new C[](32), pattern, 0.8).index == -1);
    assert(findNormalizedPreamble(capture, new C[](6), 0.8).index == -1);
    assert(findNormalizedPreamble(capture[0..2], pattern, 0.8).index == -1);
    auto onlyPulse = new C[](20);
    onlyPulse[8] = C(100,0);
    assert(findNormalizedPreamble(onlyPulse, pattern, 0.8).index == -1);
    foreach (gain; [1e-200, 1e200]) {
        auto input = new C[](20);
        foreach (k,p; pattern) input[9+k]=p*gain;
        auto result = findNormalizedPreamble(input, pattern, 0.8);
        assert(result.index == 9 && fabs(result.coherence-1)<1e-12);
    }
    import std.exception : assertThrown;
    import quartz.error : QuartzError;
    assertThrown!QuartzError(findNormalizedPreamble(capture, pattern, -0.1));
    assertThrown!QuartzError(findNormalizedPreamble(capture, pattern, double.nan));
    capture[0] = C(double.nan,0);
    assertThrown!QuartzError(findNormalizedPreamble(capture, pattern, 0.8));
}

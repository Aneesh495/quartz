module quartz.dsp.agc;

import quartz.math.approx : near;
import quartz.math.complex : Complex;
import std.algorithm.comparison : min, max;
import std.math : abs, exp, log, isFinite;
import std.exception : enforce;

// A one-pole automatic gain control in logarithmic gain. The setpoint
// is sqrt(target)/|x|, and the log-domain error contracts by (1-alpha)
// for a constant-modulus input. This avoids an unstable Euler update
// with a power error spanning hundreds of orders of magnitude.

@safe:

struct Agc {
    double target = 1;
    double alpha = 0.05;
    double gain = 1;

    Complex!double next(Complex!double x) {
        enum double lower = 1e-6, upper = 1e6;
        enforce(isFinite(target) && target > 0, "AGC target power must be finite and positive");
        enforce(isFinite(alpha) && alpha >= 0 && alpha <= 1, "AGC alpha must lie in [0,1]");
        enforce(isFinite(gain) && gain > 0, "AGC gain must be finite and positive");
        gain = min(upper, max(lower, gain));
        // Preserve the previous pre-update gain convention. A sample whose
        // mathematical product exceeds the floating range is not clipped.
        const y = x * gain;
        if (!isFinite(x.re) || !isFinite(x.im) || alpha == 0)
            return y;  // an invalid observation must not poison persistent state

        const double low = cast(double)log(lower), high = cast(double)log(upper);
        const scale = max(abs(x.re), abs(x.im));
        double desired = high; // silence can only approach the upper gain bound
        if (scale != 0) {
            // log |x| = log(scale) + log(hypot(re/scale,im/scale)).
            // Neither physical amplitude nor power needs to be representable.
            const re = x.re / scale, im = x.im / scale;
            const logAmplitude = log(scale) + 0.5 * log(re*re + im*im);
            desired = min(high, max(low, cast(double)(0.5 * log(target) - logAmplitude)));
        }
        const current = log(gain);
        const updated = current + alpha * (desired - current);
        gain = min(upper, max(lower, cast(double)exp(updated)));
        return y;
    }
}

unittest {
    auto agc = Agc(1.0, 0.02, 0.2);
    Complex!double last = Complex!double(0, 0);
    foreach (i; 0 .. 4000) {
        last = agc.next(Complex!double(0.25, -0.1));
    }
    assert(near(last.mag2(), 1.0, 0.05, 0.0));
}

unittest {
    import std.math : abs, isFinite, log, pow;
    // Constant-modulus input with gain far above its equilibrium must
    // approach the setpoint monotonically rather than rail on one sample.
    auto loud = Agc(1.0, 0.25, 100.0);
    const before = loud.gain;
    auto first = loud.next(Complex!double(0.6, 0.8));
    const after = loud.gain;
    auto quiet = Agc(4.0, 0.2, 0.5);
    quiet.next(Complex!double(0.25, 0));
    const quietExpected = pow(0.5,0.8)*pow(8.0,0.2);

    auto extreme = Agc(1.0, 0.5, 1.0);
    extreme.next(Complex!double(1e200, -1e200));
    const low = extreme.gain;
    foreach (i; 0..20) extreme.next(Complex!double(1e-200, 0));
    const recovered = extreme.gain;
    const preserved = extreme.gain;
    extreme.next(Complex!double(double.nan, 0));
    import std.stdio : writeln;
    writeln("AGC monotone step=", after, " quiet=", quiet.gain, " low=", low,
            " recovered=", recovered, " after NaN=", extreme.gain);
    assert(near(first.mag2(), 10000.0, 1e-7, 1e-7));
    assert(after >= 1.0 && after < before, "AGC gain overshot equilibrium");
    assert(abs(log(after)-0.75*log(before)) < 1e-12, "log-domain contraction");
    assert(abs(quiet.gain-quietExpected) < 1e-12, "target power determines amplitude gain");
    assert(isFinite(low) && low >= 1e-6 && recovered > 9e5, "wide dynamic-range recovery");
    assert(isFinite(extreme.gain) && extreme.gain == preserved, "nonfinite sample poisoned state");
}

unittest {
    import std.exception : assertThrown;
    auto fixed = Agc(1.0, 0.0, 2.0);
    fixed.next(Complex!double(1e200,1e200));
    assert(fixed.gain == 2.0);
    auto silent = Agc(1.0, 1.0, 1.0);
    silent.next(Complex!double(0,0));
    assert(near(silent.gain,1e6,1e-7,1e-12));
    auto invalid = Agc(0.0, 0.1, 1.0);
    assertThrown(invalid.next(Complex!double(1,0)));
    invalid = Agc(1.0, 1.1, 1.0);
    assertThrown(invalid.next(Complex!double(1,0)));
}

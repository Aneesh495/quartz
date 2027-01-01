module quartz.dsp.agc;

import quartz.math.approx : near;
import quartz.math.complex : Complex;

// A one-pole automatic gain control. The gain moves toward the value that
// puts the output power on the target. A constant-modulus input settles
// there, which is the property the test locks.

@safe:

struct Agc {
    double target = 1;
    double alpha = 0.05;
    double gain = 1;

    Complex!double next(Complex!double x) {
        Complex!double y = x * gain;
        double power = y.mag2();
        double err = target - power;
        gain += alpha * err * gain;
        if (gain < 1e-6) {
            gain = 1e-6;
        }
        if (gain > 1e6) {
            gain = 1e6;
        }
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

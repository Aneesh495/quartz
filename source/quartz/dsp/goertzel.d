module quartz.dsp.goertzel;

import quartz.math.approx : near;
import std.math : PI, cos, sin;

// Goertzel power at one bin. A tone that lands on that bin produces a large
// reading, and a tone a few bins away does not. This is the single-bin form
// of the DFT the periodogram computes in bulk.

@safe:

double goertzelPower(const(double)[] samples, int bin) {
    if (samples.length == 0) {
        return 0;
    }
    double w = 2.0 * PI * bin / cast(double) samples.length;
    double coeff = 2.0 * cos(w);
    double s0 = 0;
    double s1 = 0;
    double s2 = 0;
    foreach (x; samples) {
        s0 = x + coeff * s1 - s2;
        s2 = s1;
        s1 = s0;
    }
    return s1 * s1 + s2 * s2 - coeff * s1 * s2;
}

unittest {
    int n = 64;
    double[] tone = new double[](n);
    foreach (i; 0 .. n) {
        tone[i] = cos(2.0 * PI * 5 * i / n);
    }
    double on = goertzelPower(tone, 5);
    double off = goertzelPower(tone, 9);
    assert(on > off * 20);
    assert(near(sin(0.0), 0.0, 0.0, 0.0));
}


unittest {
    // The exact endpoint sums are independent of the resonator recurrence.
    enum n = 100_000;
    double[] dc = new double[](n);
    double[] alternating = new double[](n);
    foreach (i; 0 .. n) {
        dc[i] = 0.125;
        alternating[i] = (i % 2 == 0) ? 0.125 : -0.125;
    }
    double expected = (n * 0.125) * (n * 0.125);
    assert(near(goertzelPower(dc, 0), expected, 1e-6, 1e-12));
    assert(near(goertzelPower(alternating, n / 2), expected, 1e-6, 1e-12));
    assert(near(goertzelPower(dc, -n), expected, 1e-6, 1e-12));
    assert(near(goertzelPower(alternating, -n / 2), expected, 1e-6, 1e-12));
    assert(goertzelPower(dc, n / 2) == 0);
    assert(goertzelPower(alternating, 0) == 0);
}

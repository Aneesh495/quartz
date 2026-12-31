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
    long n = cast(long) samples.length;
    long k = cast(long) bin % n;
    if (k < 0) {
        k += n;
    }
    bool nyquist = n % 2 == 0 && k == n / 2;
    if (k == 0 || nyquist) {
        // At both endpoints the complex exponential is exactly +1 or alternating +/-1.
        // Summing those terms avoids an O(n^2) resonator state followed by cancellation.
        double total = 0.0;
        double correction = 0.0;
        foreach (i, x; samples) {
            double term = nyquist && i % 2 != 0 ? -x : x;
            double adjusted = term - correction;
            double next = total + adjusted;
            correction = (next - total) - adjusted;
            total = next;
        }
        return total * total;
    }
    double w = 2.0 * PI * cast(double) k / cast(double) n;
    double cosine = cos(w);
    double coeff = 2.0 * cosine;
    double s0 = 0;
    double s1 = 0;
    double s2 = 0;
    foreach (x; samples) {
        s0 = x + coeff * s1 - s2;
        s2 = s1;
        s1 = s0;
    }
    // This is algebraically the same terminal power, with no subtraction of
    // three large squared terms. Rounding in the recurrence itself remains.
    double re = s1 - cosine * s2;
    double im = sin(w) * s2;
    return re * re + im * im;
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

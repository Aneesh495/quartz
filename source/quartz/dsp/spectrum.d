module quartz.dsp.spectrum;

import quartz.dsp.fft : fftAny, fftRadix2;
import quartz.dsp.window : hann;
import quartz.math.complex : Complex;
import quartz.math.special : isPow2;

// A single-segment periodogram. The peak bin of a pure tone sits on the
// frequency that was asked for, which is the check that the window and the
// FFT agree on what "bin k" means.

@safe:

double[] periodogram(const(double)[] samples) {
    size_t n = samples.length;
    if (n == 0 || n > int.max) {
        return [];
    }
    auto window = hann(cast(int) n);
    auto spec = new Complex!double[](n);
    foreach (i, x; samples) {
        spec[i] = Complex!double(x * window[i], 0);
    }
    if (isPow2(n)) {
        fftRadix2(spec, false);
    } else {
        spec = fftAny(spec, false);
    }
    double[] power = new double[](n);
    foreach (i, bin; spec) {
        power[i] = bin.mag2();
    }
    return power;
}

int peakBin(const(double)[] power) {
    int best = 0;
    double mag = -1;
    if (power.length == 0) {
        return 0;
    }
    // For even n, include the unique Nyquist bin; odd n has a highest positive bin.
    size_t limit = power.length / 2 + 1;
    foreach (i; 0 .. limit) {
        if (power[i] > mag) {
            mag = power[i];
            best = cast(int) i;
        }
    }
    return best;
}

unittest {
    import std.math : PI, cos;
    int n = 256;
    double cycles = 8;
    double[] tone = new double[](n);
    foreach (i; 0 .. n) {
        tone[i] = cos(2.0 * PI * cycles * i / n);
    }
    auto power = periodogram(tone);
    assert(peakBin(power) == cast(int) cycles);
}


unittest {
    import quartz.math.approx : near;
    import quartz.dsp.fft : dftNaive;
    import std.math : PI, cos;
    double[] nyquist = new double[](64);
    foreach (i; 0 .. nyquist.length) {
        nyquist[i] = i % 2 == 0 ? 1.0 : -1.0;
    }
    assert(peakBin(periodogram(nyquist)) == 32);

    enum n = 63;
    double[] tone = new double[](n);
    auto w = hann(n);
    auto weighted = new Complex!double[](n);
    foreach (i; 0 .. n) {
        tone[i] = cos(2.0 * PI * 7 * i / n);
        weighted[i] = Complex!double(tone[i] * w[i], 0);
    }
    auto power = periodogram(tone);
    auto reference = dftNaive(weighted, false);
    assert(power.length == n);
    assert(peakBin(power) == 7);
    foreach (i; 0 .. n) {
        assert(near(power[i], reference[i].mag2(), 1e-9, 1e-10));
    }
}

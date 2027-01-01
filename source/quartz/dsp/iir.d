module quartz.dsp.iir;

import quartz.math.approx : near;
import std.math : PI, cos, sin, sqrt, tan, isFinite;
import std.exception : enforce;

// Transposed direct form II biquads. A Butterworth lowpass is a cascade of
// these sections, designed by the bilinear cookbook rather than by rooting
// the analog polynomial at runtime. DC gain of the lowpass is 1.

@safe:

struct Biquad {
    double b0 = 1;
    double b1 = 0;
    double b2 = 0;
    double a1 = 0;
    double a2 = 0;
    double z1 = 0;
    double z2 = 0;

    double next(double x) {
        double y = b0 * x + z1;
        z1 = b1 * x - a1 * y + z2;
        z2 = b2 * x - a2 * y;
        return y;
    }

    void reset() {
        z1 = 0;
        z2 = 0;
    }
}

// Binary64 direct form cannot represent arbitrarily close unit-circle poles.
// Strict Jury conditions and a DC gain consistency check reject coefficients
// whose cancellation has already destroyed the represented response.
private void validateLowpassSection(Biquad s) {
    const numerator = (s.b0+s.b1)+s.b2;
    const dc = (1.0+s.a1)+s.a2;
    const nyquist = (1.0-s.a1)+s.a2;
    enforce(isFinite(numerator) && isFinite(s.a1) && isFinite(s.a2) &&
            numerator > 0 && dc > 0 && nyquist > 0 &&
            s.a2 > -1 && s.a2 < 1 &&
            numerator >= dc*(1.0-1e-4) && numerator <= dc*(1.0+1e-4),
            "Lowpass section is not representable with stable binary64 direct-form coefficients");
}

Biquad lowpassBiquad(double cutoff, double q) {
    // cutoff in cycles per sample.
    enforce(isFinite(cutoff) && cutoff > 0 && cutoff < 0.5,
            "Lowpass cutoff must lie strictly between DC and Nyquist");
    enforce(isFinite(q) && q > 0, "Lowpass Q must be finite and positive");
    double w0 = 2.0 * PI * cutoff;
    double alpha = sin(w0) / (2.0 * q);
    double cw = cos(w0);
    // Half-angle form avoids subtracting two nearly equal numbers.
    double half = sin(PI * cutoff);
    double b0 = half * half;
    double b1 = 2.0 * b0;
    double b2 = b0;
    double a0 = 1.0 + alpha;
    double a1 = -2.0 * cw;
    double a2 = 1.0 - alpha;
    Biquad s;
    s.b0 = b0 / a0;
    s.b1 = b1 / a0;
    s.b2 = b2 / a0;
    s.a1 = a1 / a0;
    s.a2 = a2 / a0;
    validateLowpassSection(s);
    return s;
}

struct SosFilter {
    Biquad[] sections;

    double next(double x) {
        double y = x;
        foreach (ref section; sections) {
            y = section.next(y);
        }
        return y;
    }

    void reset() {
        foreach (ref section; sections) {
            section.reset();
        }
    }
}

SosFilter butterworthLowpass(int order, double cutoff) {
    enforce(order >= 1, "Butterworth order must be positive");
    enforce(isFinite(cutoff) && cutoff > 0 && cutoff < 0.5,
            "Butterworth cutoff must lie strictly between DC and Nyquist");
    SosFilter filter;
    bool odd = (order % 2) != 0;
    if (odd) {
        // The unpaired normalized analog pole at -1 maps to a real
        // digital pole under the prewarped bilinear transform.
        double k = tan(PI * cutoff);
        Biquad section;
        section.b0 = section.b1 = k / (1.0 + k);
        section.b2 = section.a2 = 0.0;
        section.a1 = (k - 1.0) / (k + 1.0);
        validateLowpassSection(section);
        filter.sections ~= section;
    }
    foreach (k; 0 .. order / 2) {
        double theta = PI * (k + (odd ? 1.0 : 0.5)) / order;
        double q = 1.0 / (2.0 * cos(theta));
        filter.sections ~= lowpassBiquad(cutoff, q);
    }
    return filter;
}

double[] runSos(SosFilter filter, const(double)[] input) {
    double[] y = new double[](input.length);
    foreach (i, x; input) {
        y[i] = filter.next(x);
    }
    return y;
}

unittest {
    auto lp = butterworthLowpass(4, 0.05);
    double[] step = new double[](400);
    step[] = 1;
    auto y = runSos(lp, step);
    assert(near(y[$ - 1], 1.0, 1e-3, 1e-3));
    double[] high = new double[](256);
    foreach (i; 0 .. high.length) {
        high[i] = cos(2.0 * PI * 0.4 * i);
    }
    auto filtered = SosFilter(lp.sections.dup);
    // sections were already run; rebuild.
    auto fresh = butterworthLowpass(4, 0.05);
    auto hy = runSos(fresh, high);
    double power = 0;
    foreach (i; hy.length / 2 .. hy.length) {
        power += hy[i] * hy[i];
    }
    power /= cast(double) (hy.length / 2);
    assert(power < 1e-3);
    auto one = lowpassBiquad(0.1, 1.0 / sqrt(2.0));
    double dc = one.b0 + one.b1 + one.b2;
    double da = 1.0 + one.a1 + one.a2;
    assert(near(dc / da, 1.0, 1e-9, 1e-9));
}

unittest {
    import std.math : abs, pow, tan;
    double responsePower(int n, double cutoff, double freq) {
        auto sections = butterworthLowpass(n, cutoff).sections;
        const w = 2.0 * PI * freq;
        double result = 1.0;
        foreach (b; sections) {
            const nr = b.b0 + b.b1*cos(w) + b.b2*cos(2*w);
            const ni = -b.b1*sin(w) - b.b2*sin(2*w);
            const dr = 1.0 + b.a1*cos(w) + b.a2*cos(2*w);
            const di = -b.a1*sin(w) - b.a2*sin(2*w);
            result *= (nr*nr+ni*ni)/(dr*dr+di*di);
        }
        return result;
    }
    // Even section formula already uses the bilinear cookbook. Confirm that
    // it is correct at low and near-Nyquist bandwidth before changing order.
    foreach (n; [2, 4, 6, 8]) foreach (cutoff; [0.04,0.17,0.43]) {
        foreach (freq; [0.01,cutoff,0.22,0.47]) {
            const expected = 1.0/(1.0+pow(tan(PI*freq)/tan(PI*cutoff),2*n));
            assert(abs(responsePower(n,cutoff,freq)-expected) < 1e-10,
                   "Even Butterworth digital power differs from the bilinear prototype");
        }
    }
    foreach (n; [1,3,5,7]) foreach (cutoff; [0.04,0.17,0.43]) {
        foreach (freq; [0.01,cutoff,0.22,0.47]) {
            const expected = 1.0/(1.0+pow(tan(PI*freq)/tan(PI*cutoff),2*n));
            assert(abs(responsePower(n,cutoff,freq)-expected) < 1e-10,
                   "Odd Butterworth digital power differs from requested order");
        }
        auto filter = butterworthLowpass(n,cutoff);
        assert(filter.sections.length == cast(size_t)((n+1)/2));
        assert(filter.sections[0].a2 == 0.0 && filter.sections[0].b2 == 0.0,
               "Odd order needs a first-order pole, not an extra biquad");
    }
}

unittest {
    import std.exception : assertThrown;
    assertThrown(butterworthLowpass(0, 0.1));
    assertThrown(butterworthLowpass(-1, 0.1));
    assertThrown(butterworthLowpass(3, 0.0));
    assertThrown(butterworthLowpass(3, 0.5));
    assertThrown(butterworthLowpass(3, double.nan));
}

unittest {
    import std.exception : assertThrown;
    import std.math : abs, sin;
    // Tiny positive input must not silently yield a zero-gain or unstable SOS.
    assertThrown(lowpassBiquad(1e-10, 0.7071067811865476));
    assertThrown(butterworthLowpass(4, 1e-10));
    assertThrown(butterworthLowpass(1, 1e-30));
    assertThrown(lowpassBiquad(0.1, 0.0));
    assertThrown(lowpassBiquad(0.1, double.nan));
    assertThrown(lowpassBiquad(0.5, 0.7));
    assertThrown(lowpassBiquad(-0.01, 0.7));
    foreach (cutoff; [1e-5, 1e-4, 0.04, 0.2, 0.49]) {
        const q = 0.7071067811865476;
        const section = lowpassBiquad(cutoff, q);
        const expected = sin(PI*cutoff) * sin(PI*cutoff) /
            (1.0 + sin(2.0*PI*cutoff)/(2.0*q));
        assert(abs(section.b0-expected) <= expected*1e-13);
        const dc = section.b0+section.b1+section.b2;
        const da = (1.0+section.a1)+section.a2;
        assert(abs(dc/da-1.0) < 1e-4);
        assert(abs(section.a2) < 1 && da > 0 && (1.0-section.a1)+section.a2 > 0);
    }
}

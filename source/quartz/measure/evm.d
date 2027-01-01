module quartz.measure.evm;

import quartz.math.approx : near;
import quartz.math.complex : Complex;
import std.math : sqrt, fabs, isFinite, frexp, ldexp;

// RMS error vector magnitude, normalized by the reference energy.
// Identical sequences score zero. A pure scale error scores the relative
// distance, which is what a constellation plot is showing numerically.

@safe:

// A scaled sum of squares represents ||v|| as scale*sqrt(ssq) without
// squaring a value at its original magnitude. Nonfinite samples retain the
// former IEEE arithmetic behavior, rather than inventing a finite score.
private struct ScaledNorm {
    double scale = 0;
    double ssq = 0;

    void add(double base, double unit = 1) {
        if (base == 0 || unit == 0) return;
        if (base > scale) {
            const ratio = scale / base;
            ssq = ssq * ratio * ratio + unit * unit;
            scale = base;
        } else {
            const ratio = (base / scale) * unit;
            ssq += ratio * ratio;
        }
    }

    void addDifference(double got, double refValue) {
        const delta = got - refValue;
        if (isFinite(delta)) {
            add(fabs(delta));
        } else {
            // Opposite-sign finite values can overflow the subtraction even
            // when the desired relative EVM is representable.
            const a = fabs(got), b = fabs(refValue);
            const base = a > b ? a : b;
            add(base, fabs(got / base - refValue / base));
        }
    }
}

// Combine bounded mantissas before applying the final exponent. A
// stand-alone scale ratio can overflow/underflow even if the actual
// normalized RMS is representable.
private double scaledRatio(double a, double b, double shape) {
    if (a == 0 || shape == 0) return 0;
    int ea, eb;
    const ma = frexp(a, ea);
    const mb = frexp(b, eb);
    return ldexp((ma / mb) * shape, ea - eb);
}

private double rawEvm(const(Complex!double)[] got, const(Complex!double)[] reference, size_t n) {
    double err = 0;
    double energy = 0;
    foreach (i; 0 .. n) {
        err += (got[i] - reference[i]).mag2();
        energy += reference[i].mag2();
    }
    if (energy == 0) return sqrt(err / n);
    return sqrt(err / energy);
}

double evmRms(const(Complex!double)[] got, const(Complex!double)[] reference) {
    const n = got.length < reference.length ? got.length : reference.length;
    if (n == 0) return 0;
    ScaledNorm error, energy;
    foreach (i; 0 .. n) {
        const a = got[i], b = reference[i];
        if (!isFinite(a.re) || !isFinite(a.im) || !isFinite(b.re) || !isFinite(b.im))
            return rawEvm(got, reference, n);
        error.addDifference(a.re, b.re);
        error.addDifference(a.im, b.im);
        energy.add(fabs(b.re));
        energy.add(fabs(b.im));
    }
    if (error.scale == 0) return 0;
    if (energy.scale == 0)
        return scaledRatio(error.scale, 1.0, sqrt(error.ssq / cast(double)n));
    return scaledRatio(error.scale, energy.scale, sqrt(error.ssq / energy.ssq));
}

unittest {
    Complex!double[] ideal = [Complex!double(1, 0), Complex!double(-1, 0)];
    assert(near(evmRms(ideal, ideal), 0.0, 1e-15, 0.0));
    Complex!double[] noisy = [Complex!double(1.1, 0), Complex!double(-0.9, 0)];
    double evm = evmRms(noisy, ideal);
    assert(evm > 0.05 && evm < 0.15);
}

unittest {
    import std.math : isFinite, ldexp;
    import std.stdio : writeln;
    // Independent scale-invariant ratios, including unrepresentable raw
    // squared magnitudes and subtraction overflow with a finite quotient.
    double[] actual;
    foreach (scale; [1.0, 1e-200, 1e200, cast(double) ldexp(1.0,-1023), 1e308]) {
        Complex!double[] reference = [Complex!double(scale, -0.5*scale), Complex!double(-0.5*scale, scale)];
        Complex!double[] got = [Complex!double(1.1*scale, -0.55*scale),
                               Complex!double(-0.55*scale, 1.1*scale)];
        actual ~= evmRms(got, reference);
    }
    actual ~= evmRms([Complex!double(-1e308,0)], [Complex!double(1e308,0)]);
    actual ~= evmRms([Complex!double(1,0)], [Complex!double(1e-200,0)]);
    actual ~= evmRms([Complex!double(1e200,0)], [Complex!double(0,0)]);
    actual ~= evmRms([Complex!double(1e-200,0)], [Complex!double(0,0)]);
    writeln("EVM scale controls: ", actual);
    bool allCorrect = true;
    foreach (i; 0 .. 5) allCorrect &= isFinite(actual[i]) && near(actual[i],0.1,1e-13,1e-13);
    allCorrect &= near(actual[5],2.0,1e-13,1e-13);
    allCorrect &= isFinite(actual[6]) && near(actual[6]/1e200,1.0,1e-13,1e-13);
    allCorrect &= isFinite(actual[7]) && near(actual[7]/1e200,1.0,1e-13,1e-13);
    allCorrect &= isFinite(actual[8]) && near(actual[8]/1e-200,1.0,1e-13,1e-13);
    assert(allCorrect,"Finite EVM ratios must not depend on representability of their raw squares");
}

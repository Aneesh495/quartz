module quartz.measure.evm;

import quartz.math.approx : near;
import quartz.math.complex : Complex;
import std.math : sqrt;

// RMS error vector magnitude, normalized by the reference energy.
// Identical sequences score zero. A pure scale error scores the relative
// distance, which is what a constellation plot is showing numerically.

@safe:

double evmRms(const(Complex!double)[] got, const(Complex!double)[] reference) {
    size_t n = got.length < reference.length ? got.length : reference.length;
    if (n == 0) {
        return 0;
    }
    double err = 0;
    double energy = 0;
    foreach (i; 0 .. n) {
        err += (got[i] - reference[i]).mag2();
        energy += reference[i].mag2();
    }
    if (energy == 0) {
        return sqrt(err / n);
    }
    return sqrt(err / energy);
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

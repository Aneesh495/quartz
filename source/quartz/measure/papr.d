module quartz.measure.papr;

import quartz.math.approx : near;
import quartz.math.complex : Complex;
import quartz.units : db10;

// Peak to average power, in decibels. A constant-modulus tone scores zero.
// OFDM does not, which is why the waveform notes talk about the backoff.

@safe:

double paprDb(const(Complex!double)[] samples) {
    if (samples.length == 0) {
        return 0;
    }
    double peak = 0;
    double mean = 0;
    foreach (s; samples) {
        double p = s.mag2();
        mean += p;
        if (p > peak) {
            peak = p;
        }
    }
    mean /= cast(double) samples.length;
    if (mean <= 0) {
        return 0;
    }
    return db10(peak / mean);
}

unittest {
    Complex!double[] tone = new Complex!double[](32);
    foreach (ref s; tone) {
        s = Complex!double(0.5, -0.5);
    }
    assert(near(paprDb(tone), 0.0, 1e-9, 1e-9));
    Complex!double[] spike = new Complex!double[](8);
    foreach (ref s; spike) {
        s = Complex!double(0, 0);
    }
    spike[3] = Complex!double(1, 0);
    assert(paprDb(spike) > 8);
}

unittest {
    import std.math : isFinite, ldexp;
    import std.stdio : writeln;
    alias C = Complex!double;
    // Independent integer powers after dividing by the common scale:
    // 2, 1, 0, 1/2. Thus peak/mean = 16/7 at every represented scale.
    double[] observed;
    foreach (scale; [1.0, 1e-200, 1e200, 1e308, cast(double)ldexp(1.0,-1070)]) {
        C[] signal=[C(scale,scale),C(-scale,0),C(0,0),C(scale/2,-scale/2)];
        observed ~= paprDb(signal);
    }
    observed ~= paprDb([C(1e308,1e308),C(-1e308,1e308)]);
    observed ~= paprDb([C(0,0),C(0,0),C(1e-300,-1e-300),C(0,0)]);
    writeln("PAPR independent scaled controls: ",observed);
    bool correct=true;
    foreach(i;0..5) correct &= isFinite(observed[i]) && near(observed[i],db10(16.0/7.0),1e-12,1e-12);
    correct &= isFinite(observed[5]) && near(observed[5],0.0,1e-12,1e-12);
    correct &= isFinite(observed[6]) && near(observed[6],db10(4.0),1e-12,1e-12);
    assert(correct,"PAPR must be scale invariant even if raw powers are unrepresentable");
    assert(paprDb([C(0,0),C(0,0)])==0);
    assert(paprDb(null)==0);
}

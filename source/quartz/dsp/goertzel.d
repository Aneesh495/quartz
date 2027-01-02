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
    // Real data has conjugate-symmetric power. Reflect the upper half
    // first; near Nyquist, modulation by (-1)^i brings the frequency to
    // the low endpoint. Form that angle from integer distance so a small
    // angle is never recovered by subtracting nearly equal radians.
    if (k > n / 2) {
        k = n - k;
    }
    bool flip = k > n / 4;
    double folded = flip ? PI * cast(double)(n - 2 * k) / cast(double)n
                         : 2.0 * PI * cast(double)k / cast(double)n;
    if (folded <= PI / 4.0) {
        // Difference-state recurrence near the repeated root at +1.
        // d_i = s_i - s_(i-1), d_i = d_(i-1) + x_i + delta*s_(i-1).
        // delta = 2 cos(w) - 2 = -4 sin(w/2)^2 without cancellation.
        double halfSine = sin(folded * 0.5);
        double delta = -4.0 * halfSine * halfSine;
        double d = 0.0;
        double state = 0.0;
        double previous = 0.0;
        foreach (i, x; samples) {
            double value = flip && i % 2 != 0 ? -x : x;
            previous = state;
            d += value + delta * previous;
            state += d;
        }
        double re = d - 0.5 * delta * previous;
        double im = sin(folded) * previous;
        return re * re + im * im;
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


unittest {
    import std.math : abs;
    import std.conv : to;
    // Two unit impulses separated by exactly a quarter of the block.
    // |1 - exp(-i*pi*k/2)|^2 is exactly 2,4,2,0 in each residue class.
    // Long blocks close to either resonator endpoint expose drift even
    // though all samples and the expected power are ordinary finite numbers.
    size_t failures=0;
    string details;
    foreach (n; [100_000, 200_000]) {
        double[] samples=new double[](n);
        samples[]=0;
        samples[0]=1;
        samples[n/4]=-1;
        foreach (k; [1, 5, n/2-1, n/2-5, -1, -5, n/4+1]) {
            int residue=(k%4+4)%4;
            double expected=residue==0?0.0:residue==2?4.0:2.0;
            double actual=goertzelPower(samples,k);
            if(abs(actual-expected)>1e-10) {
                failures++;
                details ~= " n="~to!string(n)~" k="~to!string(k)~" error="~to!string(actual-expected);
            }
        }
    }
    assert(failures==0,"Goertzel analytical two-impulse power controls: "~to!string(failures)~details);
}

unittest {
    import std.math : abs;
    // Dense ordinary-scale input and odd lengths check the modulation
    // identity, not just sparse impulses or even-length Nyquist bins.
    foreach (n; [15, 16, 31, 64, 257]) {
        double[] x=new double[](n);
        foreach (i; 0..n) x[i]=cast(double)((i*17+3)%23-11)/8.0;
        foreach (k; 0..n) {
            double re=0.0, im=0.0;
            foreach (i; 0..n) {
                double angle=2.0*PI*cast(double)((i*k)%n)/cast(double)n;
                re+=x[i]*cos(angle);
                im+=x[i]*sin(angle);
            }
            double wanted=re*re+im*im;
            assert(near(goertzelPower(x,k),wanted,1e-8,1e-10));
            assert(near(goertzelPower(x,k-n),wanted,1e-8,1e-10));
        }
    }
}

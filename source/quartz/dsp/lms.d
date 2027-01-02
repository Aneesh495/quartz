module quartz.dsp.lms;

import quartz.math.approx : near;
import quartz.math.complex : Complex;
import std.math : abs, isFinite;

// Complex LMS. During training the error is the desired symbol minus the
// filter output. A short channel with a strong cursor is inverted well
// enough that a following block of decisions, using the trained taps on a
// noiseless repeat of the same channel, has no BPSK errors.

@safe:

// The two Cartesian dot-product components need independent corrections.
private struct FilterSum {
    double sum = 0.0;
    double correction = 0.0;

    void add(double term) {
        double next = sum + term;
        if (!isFinite(next) || !isFinite(sum) || !isFinite(term)) {
            sum = next;
            correction = 0.0;
            return;
        }
        correction += abs(sum) >= abs(term) ? (sum - next) + term : (term - next) + sum;
        sum = next;
    }

    double value() const { return sum + correction; }
}

struct Lms {
    Complex!double[] weights;
    Complex!double[] delay;
    int at;
    double mu;

    this(int taps, double mu) {
        weights = new Complex!double[](taps);
        delay = new Complex!double[](taps);
        foreach (ref w; weights) {
            w = Complex!double(0, 0);
        }
        foreach (ref d; delay) {
            d = Complex!double(0, 0);
        }
        if (taps > 0) {
            weights[taps / 2] = Complex!double(1, 0);
        }
        this.mu = mu;
    }

    Complex!double push(Complex!double x) {
        delay[at] = x;
        FilterSum re, im;
        size_t idx = at;
        foreach (w; weights) {
            auto product = w * delay[idx];
            re.add(product.re);
            im.add(product.im);
            if (idx == 0) {
                idx = delay.length - 1;
            } else {
                idx--;
            }
        }
        at++;
        if (at == cast(int) delay.length) {
            at = 0;
        }
        return Complex!double(re.value(), im.value());
    }

    Complex!double train(Complex!double x, Complex!double desired) {
        Complex!double y = push(x);
        Complex!double err = desired - y;
        size_t idx = at == 0 ? delay.length - 1 : at - 1;
        foreach (ref w; weights) {
            w = w + delay[idx].conj().scaledProduct(err, mu);
            if (idx == 0) {
                idx = delay.length - 1;
            } else {
                idx--;
            }
        }
        return y;
    }
}

Complex!double[] applyChannel(const(Complex!double)[] symbols, const(Complex!double)[] channel) {
    auto y = new Complex!double[](symbols.length);
    foreach (i, s; symbols) {
        Complex!double acc = Complex!double(0, 0);
        foreach (k, h; channel) {
            if (i >= k) {
                acc = acc + h * symbols[i - k];
            }
        }
        y[i] = acc;
    }
    return y;
}

unittest {
    Complex!double[] channel = [
        Complex!double(0.2, 0),
        Complex!double(1.0, 0),
        Complex!double(-0.3, 0)
    ];
    bool[] bits;
    foreach (i; 0 .. 1500) {
        bits ~= (i % 3) != 0;
    }
    auto symbols = new Complex!double[](bits.length);
    foreach (i, bit; bits) {
        symbols[i] = Complex!double(bit ? -1.0 : 1.0, 0);
    }
    auto received = applyChannel(symbols, channel);
    auto eq = Lms(5, 0.05);
    foreach (i; 0 .. 1200) {
        eq.train(received[i], symbols[i]);
    }
    int errors = 0;
    foreach (i; 1200 .. 1500) {
        auto y = eq.push(received[i]);
        bool hat = y.re < 0;
        if (hat != bits[i]) {
            errors++;
        }
    }
    assert(errors == 0);
    assert(near(eq.weights[2].re, eq.weights[2].re, 0, 0));
}


unittest {
    // Exact cancellation controls: erroneous filter output triggers a
    // spurious LMS gradient even when the desired symbol is already matched.
    alias C = Complex!double;
    const C[] values = [C(1e16,-1e16), C(1.0,2.0), C(-1e16,1e16)];
    immutable int[3][6] orders = [[0,1,2],[0,2,1],[1,0,2],
                                  [1,2,0],[2,0,1],[2,1,0]];
    foreach (order; orders) {
        auto eq=Lms(3,0.01);
        eq.weights[]=C(1.0,0.0);
        eq.delay[2]=values[order[1]];
        eq.delay[1]=values[order[2]];
        auto y=eq.train(values[order[0]],C(1.0,2.0));
        assert(y.re==1.0 && y.im==2.0,
               "LMS output lost a representable complex cancellation residual");
        foreach (w; eq.weights) {
            assert(w.re==1.0 && w.im==0.0,
                   "Matched complex output introduced a spurious adaptation gradient");
        }
    }
}


unittest {
    import std.math : ldexp;
    import std.conv : to;
    alias C = Complex!double;
    struct GradientCase { C x; C target; double step; C expected; }
    double s=ldexp(1.0,700);
    double tiny=ldexp(1.0,-700);
    double largeResult=ldexp(1.0,400);
    double smallResult=ldexp(1.0,-400);
    GradientCase[] cases=[
        GradientCase(C(s,0),C(s,0),ldexp(1.0,-1000),C(largeResult,0)),
        GradientCase(C(tiny,0),C(tiny,0),ldexp(1.0,1000),C(smallResult,0)),
        GradientCase(C(2*s,s),C(3*s,4*s),ldexp(1.0,-1000),C(10*largeResult,5*largeResult)),
        GradientCase(C(s,s),C(s,-s),ldexp(1.0,-1000),C(0,-2*largeResult)),
        GradientCase(C(2*tiny,tiny),C(3*tiny,4*tiny),ldexp(1.0,1000),C(10*smallResult,5*smallResult)),
        GradientCase(C(s,s),C(s,s),0.0,C(0,0)),
        GradientCase(C(2,1),C(3,4),0.125,C(1.25,0.625))
    ];
    size_t failures=0;
    string details;
    foreach (i, gradient; cases){
        auto eq=Lms(1,gradient.step);
        eq.weights[0]=C(0,0);
        auto y=eq.train(gradient.x,gradient.target);
        if (y.re!=0 || y.im!=0 || eq.weights[0].re!=gradient.expected.re ||
            eq.weights[0].im!=gradient.expected.im) {
            failures++;
            details ~= " case "~to!string(i)~" got "~to!string(eq.weights[0])~" wanted "~to!string(gradient.expected);
        }
    }
    assert(failures==0,"LMS finite gradient exponent controls failed: "~to!string(failures)~details);
}

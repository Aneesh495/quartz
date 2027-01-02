module quartz.math.complex;

import quartz.math.approx : near;
import std.math : atan2, cos, fabs, hypot, sin;
import stdmath = std.math;
import std.traits : isFloatingPoint;

// Complex baseband sample. The radio stack uses one definition of magnitude,
// conjugate, and integer power so a constellation point and an FFT bin share
// their rounding.

@safe:

struct Complex(T) if (isFloatingPoint!T) {
    T re = 0;
    T im = 0;

    this(T re, T im) {
        this.re = re;
        this.im = im;
    }

    this(T re) {
        this.re = re;
        this.im = 0;
    }

    Complex conj() const {
        return Complex(re, -im);
    }

    T mag2() const {
        return re * re + im * im;
    }

    T mag() const {
        return hypot(re, im);
    }

    T arg() const {
        return atan2(im, re);
    }

    bool isZero() const {
        return re == 0 && im == 0;
    }

    Complex opUnary(string op)() const if (op == "-") {
        return Complex(cast(T) (-re), cast(T) (-im));
    }

    Complex opUnary(string op)() const if (op == "+") {
        return this;
    }

    Complex opBinary(string op)(Complex rhs) const {
        static if (op == "+") {
            return Complex(cast(T) (re + rhs.re), cast(T) (im + rhs.im));
        } else static if (op == "-") {
            return Complex(cast(T) (re - rhs.re), cast(T) (im - rhs.im));
        } else static if (op == "*") {
            return Complex(
                cast(T) (re * rhs.re - im * rhs.im),
                cast(T) (re * rhs.im + im * rhs.re));
        } else static if (op == "/") {
            return divideScaled(rhs);
        } else {
            static assert(0, "unsupported complex operator " ~ op);
        }
    }

    Complex opBinary(string op)(T rhs) const {
        static if (op == "+") {
            return Complex(cast(T) (re + rhs), im);
        } else static if (op == "-") {
            return Complex(cast(T) (re - rhs), im);
        } else static if (op == "*") {
            return Complex(cast(T) (re * rhs), cast(T) (im * rhs));
        } else static if (op == "/") {
            return Complex(cast(T) (re / rhs), cast(T) (im / rhs));
        } else {
            static assert(0, "unsupported complex operator " ~ op);
        }
    }

    Complex opBinaryRight(string op)(T lhs) const {
        static if (op == "+") {
            return Complex(cast(T) (lhs + re), im);
        } else static if (op == "-") {
            return Complex(cast(T) (lhs - re), cast(T) (-im));
        } else static if (op == "*") {
            return Complex(cast(T) (lhs * re), cast(T) (lhs * im));
        } else static if (op == "/") {
            return Complex(lhs).divideScaled(this);
        } else {
            static assert(0, "unsupported complex operator " ~ op);
        }
    }

    // Return a bounded significand and a separate common exponent for
    // two products. No product is formed in its physical exponent range.
    private static T productSum(T a, T b, T c, T d, out int exponent) {
        T p = 0;
        T q = 0;
        int ep = 0, eq = 0;
        if (a != 0 && b != 0) {
            int ea, eb;
            T ma = stdmath.frexp(a, ea);
            T mb = stdmath.frexp(b, eb);
            p = ma * mb;
            ep = ea + eb;
        }
        if (c != 0 && d != 0) {
            int ec, ed;
            T mc = stdmath.frexp(c, ec);
            T md = stdmath.frexp(d, ed);
            q = mc * md;
            eq = ec + ed;
        }
        if (p == 0) {
            exponent = eq;
            return q;
        }
        if (q == 0) {
            exponent = ep;
            return p;
        }
        exponent = ep > eq ? ep : eq;
        return stdmath.ldexp(p, ep - exponent) + stdmath.ldexp(q, eq - exponent);
    }

    // Evaluate (this * rhs) * scale before restoring the physical exponent.
    // Useful when a learning-rate or conversion factor compensates an
    // otherwise overflowing or underflowing intermediate complex product.
    Complex scaledProduct(Complex rhs, T scale) const {
        if (!stdmath.isFinite(re) || !stdmath.isFinite(im) ||
            !stdmath.isFinite(rhs.re) || !stdmath.isFinite(rhs.im) ||
            !stdmath.isFinite(scale)) {
            return this * rhs * scale;
        }
        if (scale == 0) {
            return Complex(0, 0);
        }
        int er, ei, es;
        T realPart = productSum(re, rhs.re, -im, rhs.im, er);
        T imagPart = productSum(re, rhs.im, im, rhs.re, ei);
        T factor = stdmath.frexp(scale, es);
        // Preserve exact cancellation rather than rescaling a zero mantissa.
        return Complex(
            realPart == 0 ? cast(T) 0 : stdmath.ldexp(realPart * factor, er + es),
            imagPart == 0 ? cast(T) 0 : stdmath.ldexp(imagPart * factor, ei + es));
    }

    private Complex divideScaled(Complex rhs) const {
        // Preserve the existing arithmetic behavior for nonfinite or zero
        // divisors. The finite path never squares the physical denominator.
        if (!stdmath.isFinite(re) || !stdmath.isFinite(im) ||
            !stdmath.isFinite(rhs.re) || !stdmath.isFinite(rhs.im) || rhs.isZero()) {
            T d = rhs.mag2();
            return Complex(
                cast(T) ((re * rhs.re + im * rhs.im) / d),
                cast(T) ((im * rhs.re - re * rhs.im) / d));
        }
        if (rhs.im == 0) {
            return Complex(re / rhs.re, im / rhs.re);
        }
        if (rhs.re == 0) {
            return Complex(im / rhs.im, -re / rhs.im);
        }

        T ar = fabs(rhs.re);
        T ai = fabs(rhs.im);
        T largest = ar > ai ? ar : ai;
        int ed;
        stdmath.frexp(largest, ed);
        T cr = stdmath.ldexp(rhs.re, -ed);
        T ci = stdmath.ldexp(rhs.im, -ed);
        T denominator = cr * cr + ci * ci;

        int er, ei;
        T realPart = productSum(re, rhs.re, im, rhs.im, er);
        T imagPart = productSum(im, rhs.re, -re, rhs.im, ei);
        return Complex(
            realPart == 0 ? realPart : stdmath.ldexp(realPart / denominator, er - 2 * ed),
            imagPart == 0 ? imagPart : stdmath.ldexp(imagPart / denominator, ei - 2 * ed));
    }

    Complex opOpAssign(string op)(Complex rhs) {
        this = opBinary!op(rhs);
        return this;
    }

    Complex opOpAssign(string op)(T rhs) {
        this = opBinary!op(rhs);
        return this;
    }

    // Principal square root. The branch cut is the negative real axis, and
    // the returned real part is nonnegative.
    Complex sqrt() const {
        if (stdmath.isFinite(re) && stdmath.isFinite(im)) {
            T ar = fabs(re);
            T ai = fabs(im);
            T scale = ar > ai ? ar : ai;
            if (scale == 0) {
                return Complex(0, im);
            }
            // The larger root component is sqrt(scale) times a bounded
            // factor; derive the smaller component from 2*u*v=im.
            T normalizedReal = ar / scale;
            T normalizedImag = ai / scale;
            T bounded = hypot(normalizedReal, normalizedImag);
            T large = stdmath.sqrt(scale) * stdmath.sqrt((bounded + normalizedReal) / 2);
            if (re >= 0) {
                return Complex(large, im / (2 * large));
            }
            return Complex(ai / (2 * large), stdmath.signbit(im) ? -large : large);
        }
        // Retain prior nonfinite arithmetic behavior.
        T m = mag();
        if (m == 0) {
            return Complex(0, 0);
        }
        T u = stdmath.sqrt(cast(T) ((m + re) / 2));
        T v = stdmath.sqrt(cast(T) ((m - re) / 2));
        if (im < 0) {
            v = cast(T) (-v);
        }
        return Complex(u, v);
    }

    Complex log() const {
        if (stdmath.isFinite(re) && stdmath.isFinite(im) && !isZero()) {
            T ar = fabs(re);
            T ai = fabs(im);
            T scale = ar > ai ? ar : ai;
            T other = ar > ai ? ai : ar;
            T ratio = other / scale;
            // Do not round the physical magnitude before taking its logarithm.
            return Complex(cast(T) (stdmath.log(scale) + 0.5 * stdmath.log1p(ratio * ratio)), arg());
        }
        return Complex(stdmath.log(mag()), arg());
    }

    Complex exp() const {
        if (stdmath.isFinite(re) && stdmath.isFinite(im) &&
            (re >= stdmath.log(T.max) || re <= stdmath.log(T.min_normal))) {
            // Split the magnitude only near scalar range limits. Restore
            // each Cartesian component before the second half-scale, not
            // after rounding an overflowing or subnormal magnitude.
            T half = stdmath.exp(cast(T) (re / 2));
            if (stdmath.isFinite(half)) {
                return Complex(cast(T) ((half * cos(im)) * half),
                               cast(T) ((half * sin(im)) * half));
            }
        }
        T e = stdmath.exp(re);
        return Complex(cast(T) (e * cos(im)), cast(T) (e * sin(im)));
    }

    // Integer power by squaring. Negative exponents invert first.
    Complex powi(int n) const {
        if (n == 0) {
            return Complex(1, 0);
        }
        Complex result = Complex(1, 0);
        Complex base = this;
        long e = n; // Widen before negating int.min.
        if (e < 0) {
            base = Complex(1, 0) / base;
            e = -e;
        }
        while (e > 0) {
            if ((e & 1) != 0) {
                result = result * base;
            }
            e >>= 1;
            if (e != 0) base = base * base;
        }
        return result;
    }

    static Complex cis(T theta) {
        return Complex(cos(theta), sin(theta));
    }

    static Complex fromPolar(T radius, T theta) {
        return Complex(cast(T) (radius * cos(theta)), cast(T) (radius * sin(theta)));
    }
}

alias Complex64 = Complex!double;
alias Complex32 = Complex!float;

bool nearC(T)(Complex!T a, Complex!T b, T absTol, T relTol) {
    return near(a.re, b.re, absTol, relTol) && near(a.im, b.im, absTol, relTol);
}

// Sum of squares without building an intermediate array. Used by energy
// meters and by the EVM denominator.
T energy(T)(const(Complex!T)[] xs) {
    T s = 0;
    foreach (x; xs) {
        s += x.mag2();
    }
    return s;
}

Complex!T mean(T)(const(Complex!T)[] xs) {
    Complex!T s = Complex!T(0, 0);
    if (xs.length == 0) {
        return s;
    }
    foreach (x; xs) {
        s += x;
    }
    return s / cast(T) xs.length;
}

unittest {
    alias C = Complex!double;
    C a = C(3, 4);
    assert(near(a.mag(), 5.0, 1e-12, 1e-12));
    assert(near(a.mag2(), 25.0, 1e-12, 0.0));
    C b = C(1, -2);
    C prod = a * b;
    assert(nearC(prod, C(11, -2), 1e-12, 1e-12));
    assert(nearC(a / a, C(1, 0), 1e-12, 1e-12));
    assert(nearC(2.0 * a - a, a, 1e-12, 1e-12));
    C unit = C.cis(0.4);
    assert(near(unit.mag(), 1.0, 1e-12, 1e-12));
    C root = C(-1, 0).sqrt();
    assert(nearC(root, C(0, 1), 1e-12, 1e-12));
    assert(nearC(root * root, C(-1, 0), 1e-12, 1e-12));
    C z = C(0.3, -0.7);
    assert(nearC((z.exp()).log(), z, 1e-12, 1e-12));
    assert(nearC(z.powi(5), z * z * z * z * z, 1e-10, 1e-10));
    assert(nearC(z.powi(0), C(1, 0), 1e-15, 0.0));
    assert(nearC(z.powi(-1), C(1, 0) / z, 1e-12, 1e-12));
    C[] block = [C(1, 0), C(0, 1)];
    assert(near(energy(block), 2.0, 1e-15, 0.0));
    assert(nearC(mean(block), C(0.5, 0.5), 1e-15, 0.0));
    C zero = C(0, 0);
    assert(zero.isZero());
    assert(near(fabs(C(-4, 0).mag() - 4), 0.0, 1e-15, 0.0));
}


unittest {
    import std.math : isFinite;
    alias C = Complex!double;
    // These are scale-invariant analytic quotients. The denominator square
    // in the direct formula both overflows and underflows on finite inputs.
    foreach (scale; [1e-300, 1e-200, 1e-100, 1.0, 1e100, 1e200, 1e300]) {
        auto q = C(2 * scale, -3 * scale) / C(scale, scale);
        assert(isFinite(q.re) && isFinite(q.im));
        assert(nearC(q, C(-0.5, -2.5), 1e-13, 1e-13));
        auto reciprocal = (2 * scale) / C(scale, scale);
        assert(isFinite(reciprocal.re) && isFinite(reciprocal.im));
        assert(nearC(reciprocal, C(1, -1), 1e-13, 1e-13));
    }
    auto large = C(2e200, -3e200) / C(1e-100, 1e-100);
    assert(isFinite(large.re) && isFinite(large.im));
    assert(nearC(large, C(-0.5e300, -2.5e300), 0.0, 1e-13));
    auto small = C(2e-200, -3e-200) / C(1e100, 1e100);
    assert(small.re != 0 && small.im != 0);
    assert(nearC(small, C(-0.5e-300, -2.5e-300), 0.0, 1e-13));
    // Float instantiation must preserve the same normalized arithmetic.
    alias F = Complex!float;
    foreach (scale; [1e-30f, 1e30f]) {
        auto q = F(2 * scale, -3 * scale) / F(scale, scale);
        assert(isFinite(q.re) && isFinite(q.im));
        assert(nearC(q, F(-0.5f, -2.5f), 1e-5f, 1e-5f));
    }
}


unittest {
    import std.math : ldexp, isNaN;
    import std.conv : to;
    alias F=Complex!float;
    float large=ldexp(1.0f,80);
    float small=ldexp(1.0f,-80);
    auto largeProduct=F(large,large).scaledProduct(F(large,-large),ldexp(1.0f,-120));
    assert(nearC(largeProduct,F(ldexp(1.0f,41),0),0.0f,0.0f),
           "scaled float product "~to!string(largeProduct));
    assert(nearC(F(small,0).scaledProduct(F(small,0),ldexp(1.0f,120)),
                 F(ldexp(1.0f,-40),0),0.0f,0.0f));
    alias C=Complex!double;
    auto nonfinite=C(double.infinity,0).scaledProduct(C(1,0),0);
    assert(isNaN(nonfinite.re) && isNaN(nonfinite.im));
}


unittest {
    import std.math : isFinite, ldexp, signbit;
    alias C = Complex!double;
    alias F = Complex!float;
    // Analytic dyadic controls on both sides of the cut, plus finite roots
    // of inputs whose physical magnitude overflows or whose half underflows.
    double large = ldexp(1.0, 100);
    double imag = ldexp(1.0, -20);
    double expectedLarge = ldexp(1.0, 50);
    double expectedSmall = ldexp(1.0, -71);
    uint failures;
    foreach (sign; [-1.0, 1.0]) {
        auto p = C(large, sign * imag).sqrt();
        auto n = C(-large, sign * imag).sqrt();
        if (!(p.re == expectedLarge && p.im == sign * expectedSmall)) failures++;
        if (!(n.re == expectedSmall && n.im == sign * expectedLarge)) failures++;
    }
    auto huge = C(double.max, double.max).sqrt();
    real bigRef = stdmath.sqrt(cast(real) double.max) *
        stdmath.sqrt((stdmath.sqrt(2.0L) + 1) / 2);
    real smallRef = cast(real) double.max / (2 * bigRef);
    if (!(isFinite(huge.re) && isFinite(huge.im) &&
          fabs(huge.re / bigRef - 1) < 2e-15 && fabs(huge.im / smallRef - 1) < 2e-15))
        failures++;
    double tiny = double.min_normal * double.epsilon;
    auto tinyRoot = C(0, tiny).sqrt();
    double refTiny = stdmath.sqrt(tiny) / stdmath.sqrt(2.0);
    if (!(tinyRoot.re > 0 && tinyRoot.im > 0 &&
          fabs(tinyRoot.re / refTiny - 1) < 2e-15 && fabs(tinyRoot.im / refTiny - 1) < 2e-15))
        failures++;
    auto negativeCut = C(-4, -0.0).sqrt();
    if (!(negativeCut.re == 0 && negativeCut.im == -2 && signbit(negativeCut.im))) failures++;
    auto f = F(ldexp(1.0f, 80), ldexp(1.0f, -20)).sqrt();
    if (!(f.re == ldexp(1.0f, 40) && f.im == ldexp(1.0f, -61))) failures++;
    import std.conv : to;
    assert(failures == 0, "principal root finite/cut controls failed: " ~ to!string(failures));
}

unittest {
    import std.math : ldexp, isNaN;
    import std.conv : to;
    alias C = Complex!double;
    alias F = Complex!float;
    uint failures;
    // Exact dyadic quotients, including cancelled Cartesian products at
    // large independent scales. A zero result must not acquire an exponent.
    foreach (exponents; [[600, -400], [-400, 600], [0, 0]]) {
        double n = ldexp(1.0, exponents[0]);
        double d = ldexp(1.0, exponents[1]);
        double q = ldexp(1.0, exponents[0] - exponents[1]);
        auto a = C(n, n) / C(d, d);
        auto b = C(n, -n) / C(d, d);
        auto c = C(-n, n) / C(d, -d);
        auto z = C(0, 0) / C(d, d);
        if (!(a.re == q && a.im == 0)) failures++;
        if (!(b.re == 0 && b.im == -q)) failures++;
        if (!(c.re == -q && c.im == 0)) failures++;
        if (!z.isZero()) failures++;
    }
    foreach (exponents; [[80, -40], [-40, 80]]) {
        float n = ldexp(1.0f, exponents[0]);
        float d = ldexp(1.0f, exponents[1]);
        float q = ldexp(1.0f, exponents[0] - exponents[1]);
        auto a = F(n, n) / F(d, d);
        auto b = F(n, -n) / F(d, d);
        if (!(a.re == q && a.im == 0)) failures++;
        if (!(b.re == 0 && b.im == -q)) failures++;
        if (!(F(0, 0) / F(d, d)).isZero()) failures++;
    }
    auto invalid = C(1, 0) / C(0, 0);
    assert(isNaN(invalid.re) && isNaN(invalid.im));
    assert(failures == 0, "exact dyadic quotient cancellation controls failed: " ~ to!string(failures));
}

unittest {
    import std.math : ldexp;
    import std.conv : to;
    alias C = Complex!double;
    alias F = Complex!float;
    uint failures;
    foreach (n; [-10, -1022, -1023, -1024, -1074]) {
        auto p = C(2, 0).powi(n);
        auto a = C(0, 2).powi(n);
        double expected = ldexp(1.0, n);
        if (!(p.re == expected && p.im == 0)) failures++;
        int phase = ((n % 4) + 4) % 4;
        C answer = phase == 0 ? C(expected,0) : phase == 1 ? C(0,expected) :
                   phase == 2 ? C(-expected,0) : C(0,-expected);
        if (!(a.re == answer.re && a.im == answer.im)) failures++;
    }
    foreach (n; [-126, -127, -128, -149]) {
        auto p = F(2, 0).powi(n);
        if (!(p.re == ldexp(1.0f, n) && p.im == 0)) failures++;
    }
    assert(failures == 0, "negative integer dyadic power controls failed: " ~ to!string(failures));
}

unittest {
    alias C = Complex!double;
    alias F = Complex!float;
    // The magnitude 2^31 has no positive signed int representation.
    foreach (z; [C(1,0), C(-1,0), C(0,1), C(0,-1)]) {
        auto a = z.powi(int.min);
        auto b = z.powi(int.min + 1);
        assert(a.re == 1 && a.im == 0);
        assert(b.re == z.re && b.im == z.im);
    }
    auto f = F(0,1).powi(int.min);
    assert(f.re == 1 && f.im == 0);
}

unittest {
    import std.conv : to;
    alias C = Complex!double;
    alias F = Complex!float;
    uint failed;
    // The log of the modulus is finite even when the modulus itself
    // overflows or rounds a subnormal diagonal to its axial magnitude.
    foreach (s; [double.max, double.min_normal * double.epsilon]) {
        const expected = stdmath.log(s) + 0.5 * stdmath.log(2.0);
        foreach (sign; [-1.0, 1.0]) {
            auto result = C(s, sign * s).log();
            if (!(fabs(result.re - expected) < 2e-13 &&
                  fabs(result.im - sign * stdmath.PI / 4) < 1e-15)) failed++;
        }
    }
    foreach (s; [float.max, float.min_normal * float.epsilon]) {
        const expected = stdmath.log(cast(double)s) + 0.5 * stdmath.log(2.0);
        auto result = F(s,s).log();
        if (!(fabs(result.re - expected) < 2e-5 && fabs(result.im - stdmath.PI / 4) < 1e-6)) failed++;
    }
    auto cut = C(-1, -0.0).log();
    if (!(cut.re == 0 && fabs(cut.im + cast(double) stdmath.PI) < 1e-15 && stdmath.signbit(cut.im))) failed++;
    assert(failed == 0, "complex logarithm exponent controls failed: " ~ to!string(failed));
}

unittest {
    import std.conv : to;
    import std.math : isFinite;
    alias C=Complex!double;
    alias F=Complex!float;
    uint failed;
    // Magnitude exceeds the scalar range but both Cartesian components fit.
    double re=stdmath.log(double.max)+0.2;
    double phase=cast(double)(stdmath.PI/4);
    double expected=(stdmath.exp(re-stdmath.log(double.max))*stdmath.cos(phase))*double.max;
    foreach (sign; [-1.0,1.0]) {
        auto a=C(re,sign*phase).exp();
        if (!(isFinite(a.re)&&isFinite(a.im)&&fabs(a.re/expected-1)<2e-13&&
              fabs(a.im/(sign*expected)-1)<2e-13)) failed++;
    }
    double smallest=double.min_normal*double.epsilon;
    auto tiny=C(stdmath.log(smallest)+stdmath.log(2.4),phase).exp();
    // 2.4 / sqrt(2) rounds to two scalar subnormal units, not one.
    if (!(tiny.re==2*smallest&&tiny.im==2*smallest)) failed++;
    float r=stdmath.log(float.max)+0.2f;
    float p=cast(float)(stdmath.PI/4);
    float reference=cast(float)((stdmath.exp(cast(double)r-stdmath.log(cast(double)float.max))*
                                 stdmath.cos(cast(double)p))*float.max);
    auto f=F(r,p).exp();
    if (!(isFinite(f.re)&&isFinite(f.im)&&fabs(f.re/reference-1)<2e-5f&&fabs(f.im/reference-1)<2e-5f)) failed++;
    float minf=float.min_normal*float.epsilon;
    auto ft=F(stdmath.log(minf)+stdmath.log(2.4f),p).exp();
    if (!(ft.re==2*minf&&ft.im==2*minf)) failed++;
    assert(failed==0,"complex exponential range controls failed: "~to!string(failed));
}

module quartz.mimo.equalize;

import quartz.math.complex : Complex, nearC;
import quartz.math.factor : factorLu, qrMgs;
import quartz.error : QuartzError;
import std.math : fabs, frexp, isFinite, ldexp, sqrt;
import quartz.math.matrix : Matrix, nearM;
import quartz.channel.rng : Xoshiro256;

// Flat MIMO: y = H x + n. Zero forcing inverts a square channel with LU.
// MMSE solves an equivalent augmented regularized least-squares problem.
// Power-of-two scaling keeps both factorization inputs in a useful range.

@safe:

alias C = Complex!double;

// frexp gives an exponent even when 2^exponent itself is not representable.
private int commonExponent(Matrix!C a, double extra = 0) {
    double peak = extra;
    foreach (v; a.a) {
        if (!isFinite(v.re) || !isFinite(v.im))
            throw new QuartzError("nonfinite MIMO input");
        if (fabs(v.re) > peak) peak = fabs(v.re);
        if (fabs(v.im) > peak) peak = fabs(v.im);
    }
    int exponent = 0;
    if (peak != 0) frexp(peak, exponent);
    return exponent;
}

private Matrix!C scaleByExponent(Matrix!C a, int exponent) {
    auto result = a.dup();
    foreach (ref v; result.a) {
        v = C(ldexp(v.re, exponent), ldexp(v.im, exponent));
        if (!isFinite(v.re) || !isFinite(v.im))
            throw new QuartzError("MIMO scaled result exceeds finite range");
    }
    return result;
}

Matrix!C zfEqualize(Matrix!C channel, Matrix!C y) {
    int hExp = commonExponent(channel);
    int yExp = commonExponent(y);
    auto lu = factorLu(scaleByExponent(channel, -hExp));
    Matrix!C x;
    if (!lu.solve(scaleByExponent(y, -yExp), x)) {
        return Matrix!C(channel.cols, y.cols);
    }
    return scaleByExponent(x, yExp - hExp);
}

Matrix!C mmseEqualize(Matrix!C channel, Matrix!C y, double noiseVar) {
    if (!isFinite(noiseVar) || noiseVar < 0)
        throw new QuartzError("MMSE requires finite nonnegative noise variance");
    if (channel.rows == 0 || channel.cols == 0 || y.rows != channel.rows)
        throw new QuartzError("MMSE channel and observation shape mismatch");
    if (noiseVar == 0 && channel.rows == channel.cols)
        return zfEqualize(channel, y);

    // Minimize ||[H; sqrt(v) I] x - [y; 0]||^2, without forming H^H H.
    // Normalize H and sqrt(v) together; normalize y independently and undo
    // the resulting scalar change of variables after the triangular solve.
    double regularizer = sqrt(noiseVar);
    int hExp = commonExponent(channel, regularizer);
    int yExp = commonExponent(y);
    auto h = scaleByExponent(channel, -hExp);
    auto rhs = scaleByExponent(y, -yExp);
    size_t n = h.cols;
    auto augmented = Matrix!C(h.rows + n, n);
    auto observed = Matrix!C(h.rows + n, rhs.cols);
    foreach (i; 0 .. h.rows) {
        foreach (j; 0 .. n) augmented[i, j] = h[i, j];
        foreach (j; 0 .. rhs.cols) observed[i, j] = rhs[i, j];
    }
    foreach (i; 0 .. n) augmented[h.rows + i, i] = C(ldexp(regularizer, -hExp), 0);
    Matrix!C q, r;
    // A numerically rank-deficient augmented system is an explicit failure,
    // not permission to silently discard a positive noise regularizer.
    qrMgs(augmented, q, r);
    auto projected = q.hermitian() * observed;
    auto x = Matrix!C(n, rhs.cols);
    foreach (col; 0 .. rhs.cols) {
        for (size_t ii = n; ii > 0; ) {
            ii--;
            C sum = projected[ii, col];
            foreach (j; ii + 1 .. n) sum = sum - r[ii, j] * x[j, col];
            x[ii, col] = sum / r[ii, ii];
        }
    }
    return scaleByExponent(x, yExp - hExp);
}

unittest {
    auto rng = Xoshiro256(23);
    auto h = Matrix!C(2, 2);
    foreach (i; 0 .. 2) {
        foreach (j; 0 .. 2) {
            h[i, j] = rng.nextComplexGaussian();
        }
    }
    auto x = Matrix!C(2, 1);
    x[0, 0] = C(0.3, -0.4);
    x[1, 0] = C(-0.7, 0.2);
    auto y = h * x;
    auto zf = zfEqualize(h, y);
    assert(nearC(zf[0, 0], x[0, 0], 1e-8, 1e-8));
    assert(nearC(zf[1, 0], x[1, 0], 1e-8, 1e-8));
    auto mmse = mmseEqualize(h, y, 0.0);
    assert(nearC(mmse[0, 0], x[0, 0], 1e-6, 1e-6));
    assert(nearC(mmse[1, 0], x[1, 0], 1e-6, 1e-6));
    auto eye = h.hermitian() * h;
    assert(eye.rows == 2);
    assert(nearM(h, h, 0.0));
}


unittest {
    // LU must be able to divide by its finite large pivots, not collapse
    // a well-conditioned common-scale channel into NaN or zero.
    auto h = Matrix!C.fromRows([
        [C(2e200, 1e200), C(0.5e200, -0.25e200)],
        [C(1e200, 0), C(-1e200, 2e200)]
    ]);
    auto sent = Matrix!C.fromRows([[C(0.25, -0.5)], [C(-0.5, 0.125)]]);
    auto received = h * sent;
    auto decoded = zfEqualize(h, received);
    assert(nearC(decoded[0, 0], sent[0, 0], 1e-13, 1e-13));
    assert(nearC(decoded[1, 0], sent[1, 0], 1e-13, 1e-13));
}

unittest {
    import std.stdio : writeln;
    bool zfOk = true, mmseOk = true;
    // A diagonal complex channel admits an independent scalar ridge solution:
    // xhat_i = |h_i|^2/(|h_i|^2 + variance) * x_i for a noiseless observation.
    auto sent = Matrix!C.fromRows([[C(0.25, -0.5), C(0.5, 0.25)],
                                   [C(-0.5, 0.125), C(0.25, -0.75)]]);
    foreach (exponent; [-512, 0, 512]) {
        double s = ldexp(1.0, exponent);
        double variance = ldexp(1.0, 2 * exponent - 4);
        auto h = Matrix!C.fromRows([[C(2*s, s), C(0, 0)],
                                    [C(0, 0), C(0, s)]]);
        auto received = h * sent;
        auto zf = zfEqualize(h, received);
        auto mmse = mmseEqualize(h, received, variance);
        foreach (i; 0 .. 2) {
            double energy = i == 0 ? 5.0 : 1.0;
            foreach (j; 0 .. 2) {
                C expected = sent[i, j] * C(energy/(energy + 0.0625), 0);
                zfOk = zfOk && isFinite(zf[i, j].re) && isFinite(zf[i, j].im)
                       && nearC(zf[i, j], sent[i, j], 1e-12, 1e-12);
                mmseOk = mmseOk && isFinite(mmse[i, j].re) && isFinite(mmse[i, j].im)
                       && nearC(mmse[i, j], expected, 1e-12, 1e-12);
            }
        }
    }
    writeln("scale invariance ZF=", zfOk, " MMSE=", mmseOk);
    assert(zfOk && mmseOk, "scaled equalizers must preserve their analytic solutions");
    auto wide = Matrix!C.fromRows([[C(1,0), C(1,0)]]);
    auto ridge = mmseEqualize(wide, Matrix!C.fromRows([[C(2,0)]]), 1);
    assert(nearC(ridge[0,0], C(2.0/3,0), 1e-12, 1e-12));
    assert(nearC(ridge[1,0], C(2.0/3,0), 1e-12, 1e-12));
}

module quartz.mimo.equalize;

import quartz.math.complex : Complex, nearC;
import quartz.math.factor : cholesky, factorLu;
import quartz.math.matrix : Matrix, fromReal, nearM;
import quartz.channel.rng : Xoshiro256;

// Flat MIMO: y = H x + n. Zero forcing inverts a square channel with LU.
// MMSE solves (H^H H + σ^2 I) x = H^H y with a Hermitian Cholesky factor.
// Both are checked on a noiseless draw, where they have to agree.

@safe:

alias C = Complex!double;

Matrix!C zfEqualize(Matrix!C channel, Matrix!C y) {
    auto lu = factorLu(channel);
    Matrix!C x;
    if (!lu.solve(y, x)) {
        return Matrix!C(channel.cols, y.cols);
    }
    return x;
}

Matrix!C mmseEqualize(Matrix!C channel, Matrix!C y, double noiseVar) {
    auto gram = channel.hermitian() * channel;
    size_t n = gram.rows;
    foreach (i; 0 .. n) {
        gram[i, i] = gram[i, i] + fromReal!C(noiseVar);
    }
    Matrix!C lower;
    auto rhs = channel.hermitian() * y;
    if (!cholesky(gram, lower)) {
        return zfEqualize(channel, y);
    }
    // Solve L L^H x = rhs by forward and back substitution.
    size_t k = rhs.cols;
    auto x = Matrix!C(n, k);
    foreach (col; 0 .. k) {
        C[] z = new C[](n);
        foreach (i; 0 .. n) {
            C sum = rhs[i, col];
            foreach (j; 0 .. i) {
                sum = sum - lower[i, j] * z[j];
            }
            z[i] = sum / lower[i, i];
        }
        for (size_t ii = n; ii > 0; ) {
            ii--;
            C sum = z[ii];
            foreach (j; ii + 1 .. n) {
                sum = sum - lower[j, ii].conj() * x[j, col];
            }
            x[ii, col] = sum / lower[ii, ii].conj();
        }
    }
    return x;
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
    import std.math : ldexp, isFinite;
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

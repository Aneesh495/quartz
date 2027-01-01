module quartz.coding.bcjr;

import quartz.coding.convolutional : ConvSpec, convEncode, convExample;
import quartz.coding.viterbi : bipolarFromBits, viterbiDecode;
import quartz.error : QuartzError;
import std.math : exp, log, log1p, isFinite;

// Log-domain BCJR for a rate 1/n feedforward code. Normalize independent
// forward/backward rows in log units; their common offsets cancel in odds.

@safe:

private int stepState(int state, int bit, int memory) {
    int nstate = 1 << memory;
    return bit | ((state << 1) & (nstate - 1));
}

private bool branchBit(ConvSpec spec, int state, int bit, int polyIndex) {
    int mem = spec.memory();
    uint poly = spec.polys[polyIndex];
    bool y = false;
    if ((poly & 1u) != 0 && bit == 1) {
        y = !y;
    }
    foreach (i; 0 .. mem) {
        bool tap = ((state >> i) & 1) != 0;
        if (((poly >> (i + 1)) & 1u) != 0 && tap) {
            y = !y;
        }
    }
    return y;
}

// Negative infinity represents an impossible path, not a clipped probability.
private double logAdd(double a, double b) {
    if (a == -double.infinity) return b;
    if (b == -double.infinity) return a;
    double hi = a > b ? a : b;
    double lo = a > b ? b : a;
    return hi + log1p(exp(lo - hi));
}

private void normalizeLog(double[] row) {
    double peak = -double.infinity;
    foreach (v; row) if (v > peak) peak = v;
    if (peak != -double.infinity)
        foreach (ref v; row) v -= peak;
}

double[] bcjrLlr(ConvSpec spec, const(double)[] p0, int infoBits, bool terminated) {
    if (spec.constraint < 2 || spec.constraint > 30 || spec.polys.length == 0 ||
        infoBits < 0 || (terminated && infoBits > int.max - spec.memory()))
        throw new QuartzError("invalid BCJR trellis");
    int mem = spec.memory();
    int nstate = 1 << mem;
    int nout = spec.outputs();
    int steps = infoBits + (terminated ? mem : 0);
    if (cast(ulong) steps * nout > p0.length)
        throw new QuartzError("BCJR observation is short");

    // Precompute observations once. log1p retains information near p=0.
    auto log0 = new double[](cast(size_t) steps * nout);
    auto log1 = new double[](log0.length);
    foreach (i; 0 .. log0.length) {
        double p = p0[i];
        if (!isFinite(p) || p < 0 || p > 1)
            throw new QuartzError("invalid BCJR observation probability");
        log0[i] = p == 0 ? -double.infinity : log(p);
        log1[i] = p == 1 ? -double.infinity : log1p(-p);
    }
    double branchMetric(int t, int state, int bit) {
        double result = 0;
        foreach (p; 0 .. nout) {
            size_t index = cast(size_t) t * nout + p;
            result += branchBit(spec, state, bit, p) ? log1[index] : log0[index];
        }
        return result;
    }

    auto alpha = new double[][](cast(size_t) steps + 1, nstate);
    auto beta = new double[][](cast(size_t) steps + 1, nstate);
    foreach (ref row; alpha) row[] = -double.infinity;
    foreach (ref row; beta) row[] = -double.infinity;
    alpha[0][0] = 0;
    foreach (t; 0 .. steps) {
        int inputs = (!terminated || t < infoBits) ? 2 : 1;
        foreach (state; 0 .. nstate) {
            if (alpha[t][state] == -double.infinity) continue;
            foreach (bit; 0 .. inputs) {
                int nxt = stepState(state, bit, mem);
                double mass = alpha[t][state] + branchMetric(t, state, bit);
                alpha[t + 1][nxt] = logAdd(alpha[t + 1][nxt], mass);
            }
        }
        normalizeLog(alpha[t + 1]);
    }
    if (terminated) beta[steps][0] = 0;
    else beta[steps][] = 0;
    for (int t = steps - 1; t >= 0; t--) {
        int inputs = (!terminated || t < infoBits) ? 2 : 1;
        foreach (state; 0 .. nstate) {
            foreach (bit; 0 .. inputs) {
                int nxt = stepState(state, bit, mem);
                double mass = branchMetric(t, state, bit) + beta[t + 1][nxt];
                beta[t][state] = logAdd(beta[t][state], mass);
            }
        }
        normalizeLog(beta[t]);
    }
    if (beta[0][0] == -double.infinity)
        throw new QuartzError("BCJR observation excludes every codeword");
    auto llr = new double[](infoBits);
    foreach (t; 0 .. infoBits) {
        double[2] mass = [-double.infinity, -double.infinity];
        foreach (state; 0 .. nstate) {
            if (alpha[t][state] == -double.infinity) continue;
            foreach (bit; 0 .. 2) {
                int nxt = stepState(state, bit, mem);
                double post = alpha[t][state] + branchMetric(t, state, bit) + beta[t + 1][nxt];
                mass[bit] = logAdd(mass[bit], post);
            }
        }
        // Exact one-sided support produces signed infinity. Both sides
        // impossible would contradict the global support check above.
        llr[t] = mass[0] - mass[1];
    }
    return llr;
}

double[] softToP0(const(double)[] bipolar) {
    auto p0 = new double[](bipolar.length);
    foreach (i, s; bipolar) {
        if (s != s) throw new QuartzError("invalid BCJR soft observation");
        // Neither exponent is positive, even when doubling s overflows.
        double e = exp(s >= 0 ? -2 * s : 2 * s);
        p0[i] = s >= 0 ? 1 / (1 + e) : e / (1 + e);
    }
    return p0;
}

bool[] hardFromLlr(const(double)[] llr) {
    bool[] bits = new bool[](llr.length);
    foreach (i, v; llr) {
        bits[i] = v < 0;
    }
    return bits;
}

unittest {
    auto spec = convExample();
    bool[] msg = [true, false, true, true, false, false, true];
    auto coded = convEncode(spec, msg, true);
    auto soft = bipolarFromBits(coded);
    auto p0 = softToP0(soft);
    auto llr = bcjrLlr(spec, p0, cast(int) msg.length, true);
    assert(hardFromLlr(llr) == msg);
    auto vit = viterbiDecode(spec, soft, cast(int) msg.length, true);
    assert(vit == msg);
    // A mild sign error on two coded bits. Both decoders see the same soft
    // values and must agree, even if the word is no longer trivial.
    soft[2] = -0.2;
    soft[5] = 0.15;
    auto p1 = softToP0(soft);
    auto hardBcjr = hardFromLlr(bcjrLlr(spec, p1, cast(int) msg.length, true));
    auto hardVit = viterbiDecode(spec, soft, cast(int) msg.length, true);
    assert(hardBcjr == hardVit);
}

unittest {
    import std.math : log, log1p, fabs, isFinite;
    import std.exception : assertThrown;
    // Two tiny likelihoods and thirty near-certain conflicting observations:
    // both complete codeword products underflow, but their odds are finite.
    uint[] polys = new uint[](32);
    polys[] = 1u;
    double[] p = new double[](32);
    p[] = 0.9999999999999999;
    p[0..2] = 1e-200;
    auto llr = bcjrLlr(ConvSpec(2, polys), p, 1, false);
    double expected = 0;
    foreach (x; p) expected += log(x) - log1p(-x);
    assert(isFinite(llr[0]) && fabs(llr[0] - expected) < 1e-9,
        "finite odds lost when both codeword masses underflow");
    auto saturated = softToP0([1000.0, -1000.0, 0.0]);
    assert(saturated == [1.0, 0.0, 0.5]);
    assertThrown!QuartzError(bcjrLlr(ConvSpec(2, [1u, 1u]), [0.0, 1.0], 1, false));
    auto exact = ConvSpec(2, [1u]);
    assert(bcjrLlr(exact, [1.0], 1, false)[0] == double.infinity);
    assert(bcjrLlr(exact, [0.0], 1, false)[0] == -double.infinity);
    foreach (bad; [-0.01, 1.01, double.nan, double.infinity])
        assertThrown!QuartzError(bcjrLlr(exact, [bad], 1, false));
}

unittest {
    import std.math : fabs, log, log1p, exp;
    // Enumerate complete codewords rather than use a second trellis.
    foreach (terminated; [false, true]) {
        uint[] polys = new uint[](32);
        polys[0..16] = 1u;
        polys[16..32] = 3u;
        auto spec = ConvSpec(2, polys);
        enum n = 3;
        double[] p = new double[]((n + (terminated ? 1 : 0)) * 32);
        foreach (i; 0 .. p.length)
            p[i] = i % 16 < 2 ? 1e-200 : (i % 3 == 0 ? 0.9 : 0.9999999999999999);
        double[8] weights;
        foreach (word; 0 .. 8) {
            bool[] bits = new bool[](n);
            foreach (i; 0 .. n) bits[i] = (word & (1 << i)) != 0;
            auto coded = convEncode(spec, bits, terminated);
            double weight = 0;
            foreach (i, b; coded) weight += b ? log1p(-p[i]) : log(p[i]);
            weights[word] = weight;
        }
        auto actual = bcjrLlr(spec, p, n, terminated);
        foreach (i; 0 .. n) {
            double[2] peak = [-double.infinity, -double.infinity];
            double[2] total = [0.0, 0.0];
            foreach (word, w; weights) {
                auto bit = (word >> i) & 1;
                if (w > peak[bit]) peak[bit] = w;
            }
            foreach (word, w; weights) {
                auto bit = (word >> i) & 1;
                total[bit] += exp(w - peak[bit]);
            }
            double expected = (peak[0] - peak[1]) + log(total[0]) - log(total[1]);
            assert(fabs(actual[i] - expected) < 1e-9);
        }
    }
}

module quartz.dsp.cic;

import quartz.math.approx : near;

// A cascaded integrator-comb decimator. The DC gain of an N-stage comb with
// rate change R and differential delay M is (R*M)^N. The test locks that
// gain and checks that a constant input decimates to a constant output.

@safe:

struct CicDecimator {
    int stages;
    int rate;
    int delay;
    double[] integ;
    double[] combPrev;
    double[] combState;
    int phase;

    this(int stages, int rate, int delay) {
        this.stages = stages;
        this.rate = rate;
        this.delay = delay < 1 ? 1 : delay;
        integ = new double[](stages);
        combPrev = new double[](stages);
        combState = new double[](stages);
        integ[] = 0;
        combPrev[] = 0;
        combState[] = 0;
    }

    double dcGain() const {
        double g = 1;
        foreach (_; 0 .. stages) {
            g *= rate * delay;
        }
        return g;
    }

    bool next(double x, out double y) {
        double v = x;
        foreach (ref acc; integ) {
            acc += v;
            v = acc;
        }
        phase++;
        if (phase < rate) {
            return false;
        }
        phase = 0;
        foreach (s; 0 .. stages) {
            double delayed = combState[s];
            combState[s] = v;
            double diff = v - delayed;
            v = diff;
        }
        y = v;
        return true;
    }
}

unittest {
    auto cic = CicDecimator(2, 4, 1);
    assert(near(cic.dcGain(), 16.0, 0.0, 0.0));
    int produced = 0;
    double last = 0;
    foreach (i; 0 .. 64) {
        double y;
        if (cic.next(1.0, y)) {
            produced++;
            last = y;
        }
    }
    assert(produced == 16);
    assert(near(last, cic.dcGain(), 1e-9, 1e-9));
}

unittest {
    import std.math : abs;
    // Independent impulse response: N literal convolutions of a length-R*M box.
    foreach (n; 1 .. 4) foreach (rate; 2 .. 5) foreach (delay; 1 .. 4) {
        const width = rate * delay;
        double[] weights = [1.0];
        foreach (_; 0 .. n) {
            double[] nextWeights = new double[](weights.length + width - 1);
            nextWeights[] = 0.0;
            foreach (j, w; weights) foreach (k; 0 .. width) nextWeights[j + k] += w;
            weights = nextWeights;
        }
        auto cic = CicDecimator(n, rate, delay);
        size_t outputCount;
        foreach (i; 0 .. cast(int)(weights.length + width * 2)) {
            double y;
            bool produced = cic.next(i == 0 ? 1.0 : 0.0, y);
            assert(produced == ((i + 1) % rate == 0));
            if (produced) {
                double expected = i < cast(int)weights.length ? weights[i] : 0.0;
                assert(abs(y - expected) < 1e-10, "CIC literal impulse differs for differential delay");
                outputCount++;
            }
        }
        assert(outputCount > 0);
    }
}

unittest {
    import std.math : abs;
    // Three cascaded length-four windows, high DC with exact dyadic variations.
    // A persistent integrator's internal values grow as t^3; this finite
    // convolution oracle has no long-lived accumulation.
    const double[] coeff = [1,3,6,10,12,12,10,6,3,1];
    auto cic = CicDecimator(3,4,1);
    double[] input = new double[](100000);
    foreach (i; 0 .. input.length) {
        input[i] = 1_000_000.0 + cast(double)(i % 11) * 0.25;
        double y;
        if (cic.next(input[i], y)) {
            double expected = 0.0;
            foreach (j, w; coeff) if (i >= j) expected += w * input[i-j];
            assert(abs(y - expected) < 1e-6, "CIC long-stream cancellation altered finite-window sum");
        }
    }
}

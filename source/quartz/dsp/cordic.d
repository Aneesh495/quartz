module quartz.dsp.cordic;

import quartz.math.approx : near;
import std.math : PI, atan, cos, sin, sqrt, abs, isFinite, copysign;
import std.exception : enforce;

// Circular CORDIC in vectoring and rotation modes. The gain is the product
// of the secants of the arctangents of 2^{-k} and is divided out so the
// result matches atan2 and cis, not the raw CORDIC magnitude.

@safe:

enum int cordicIters = 24;

double[cordicIters] cordicAngles() {
    double[cordicIters] table;
    foreach (k; 0 .. cordicIters) {
        table[k] = atan(1.0 / (2.0 ^^ k));
    }
    return table;
}

double cordicGain() {
    double g = 1;
    foreach (k; 0 .. cordicIters) {
        double d = 1.0 / (2.0 ^^ k);
        g *= sqrt(1.0 + d * d);
    }
    return g;
}

void cordicRotate(double theta, out double cosine, out double sine) {
    auto table = cordicAngles();
    double x = 1.0 / cordicGain();
    double y = 0;
    // One bounded remainder, then fold the opposite half-plane into
    // [-pi/2,pi/2]. The circular elementary angles only cover about 1.743
    // radians, not the entire principal interval [-pi,pi].
    // Beyond this input bound a binary64 turn constant cannot preserve
    // enough argument-reduction precision for the 24-step contract.
    enforce(isFinite(theta)&&abs(theta)<=1e8,"CORDIC angle outside supported finite range");
    const double pi=cast(double)PI;
    double z=theta%(2*pi);
    if(z>pi)z-=2*pi;
    if(z<-pi)z+=2*pi;
    double sign=1;
    if(z>pi/2){z-=pi;sign=-1;}
    else if(z<-pi/2){z+=pi;sign=-1;}
    foreach (k, ang; table) {
        double x2 = x;
        double y2 = y;
        double shift = 1.0 / (2.0 ^^ k);
        if (z >= 0) {
            x = x2 - y2 * shift;
            y = y2 + x2 * shift;
            z -= ang;
        } else {
            x = x2 + y2 * shift;
            y = y2 - x2 * shift;
            z += ang;
        }
    }
    cosine = sign*x;
    sine = sign*y;
}

double cordicAtan2(double y, double x) {
    auto table = cordicAngles();
    enforce(isFinite(x)&&isFinite(y)&&(x!=0||y!=0),"CORDIC vector must be finite and nonzero");
    const double pi=cast(double)PI;
    if(x==0)return copysign(pi/2,y);
    if(y==0)return x<0?copysign(pi,y):y;
    // CORDIC vectoring is homogeneous. Scaling by the largest magnitude
    // avoids overflow of x+y and loss of shifts in subnormal vectors.
    const double scale=abs(x)>abs(y)?abs(x):abs(y);
    double xx=x/scale;
    double yy=y/scale;
    double z = 0;
    bool flip = false;
    if (xx < 0) {
        xx = -xx;
        yy = -yy;
        flip = true;
    }
    foreach (k, ang; table) {
        double x2 = xx;
        double y2 = yy;
        double shift = 1.0 / (2.0 ^^ k);
        if (yy >= 0) {
            xx = x2 + y2 * shift;
            yy = y2 - x2 * shift;
            z += ang;
        } else {
            xx = x2 - y2 * shift;
            yy = y2 + x2 * shift;
            z -= ang;
        }
    }
    if (flip) {
        // Negating both components subtracted pi from the angle.
        if (y >= 0) {
            z = PI + z;
        } else {
            z = -PI + z;
        }
    }
    return z;
}

unittest {
    double c;
    double s;
    cordicRotate(0.7, c, s);
    assert(near(c, cos(0.7), 1e-6, 1e-6));
    assert(near(s, sin(0.7), 1e-6, 1e-6));
    cordicRotate(-1.2, c, s);
    assert(near(c, cos(-1.2), 1e-6, 1e-6));
    assert(near(s, sin(-1.2), 1e-6, 1e-6));
    assert(near(cordicAtan2(1, 1), PI / 4, 1e-6, 1e-6));
    assert(near(cordicAtan2(-1, 1), -PI / 4, 1e-6, 1e-6));
    assert(near(cordicAtan2(1, -1), 3 * PI / 4, 1e-5, 1e-5));
    assert(near(cordicAtan2(-1, -2), atan2Ref(-1, -2), 1e-5, 1e-5));
}

private double atan2Ref(double y, double x) {
    import std.math : atan2;
    return atan2(y, x);
}

unittest {
    import std.math : abs, isFinite, atan2;
    double c,s;
    foreach(theta; [-PI,-3*PI/4,-2.0,2.0,3*PI/4,PI,7*PI/4,-9*PI/4]) {
        cordicRotate(theta,c,s);
        assert(abs(c-cos(theta))<5e-7 && abs(s-sin(theta))<5e-7,
               "CORDIC rotation left the circular convergence interval");
    }
    foreach(scale; [1e-300,1.0,1e300,1e308]) {
        foreach(sign; [1.0,-1.0]) {
            const y=scale*sign,x=scale;
            const got=cordicAtan2(y,x);
            assert(isFinite(got)&&abs(got-atan2(y,x))<5e-7,
                   "CORDIC vectoring should be invariant under finite magnitude scaling");
        }
    }
}

unittest {
    import std.exception : assertThrown;
    double c,s;
    foreach(theta; [1e6+0.3,-1e6-0.7,1e8-0.1]) {
        cordicRotate(theta,c,s);
        assert(abs(c-cos(theta))<5e-7&&abs(s-sin(theta))<5e-7);
    }
    assertThrown(cordicRotate(1e20,c,s));
    assertThrown(cordicRotate(double.infinity,c,s));
    assertThrown(cordicRotate(double.nan,c,s));
    assertThrown(cordicAtan2(0,0));
    assertThrown(cordicAtan2(double.infinity,1));
    assert(cordicAtan2(1,0)==cast(double)(PI/2));
    assert(cordicAtan2(-1,0)==-cast(double)(PI/2));
    assert(cordicAtan2(0,-1)==cast(double)PI);
    assert(cordicAtan2(-0.0,-1)==-cast(double)PI);
}

// Expansion on alternating Chua flights with one extremum per pair.
// Adapted from research/chua_census/census.cpp. See
// results/chua-alternation/README.md for the theorem and build flags.
#if defined(NDEBUG) || defined(__FAST_MATH__)
#error "Interval checks require assertions and strict IEEE arithmetic."
#endif
#include <algorithm>
#include <cassert>
#include <cfenv>
#include <cfloat>
#include <charconv>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <limits>
#include <map>
#include <utility>
#include <vector>

static_assert(std::numeric_limits<double>::is_iec559 && DBL_MANT_DIG == 53 &&
              FLT_EVAL_METHOD == 0);
using std::max;
using std::min;
// Closed intervals. Every rounded arithmetic endpoint is padded in hull().
struct I {
  double l, h;
  I() : l(0), h(0) {}
  I(double x) : l(x), h(x) {}
  I(double x, double y) : l(x), h(y) {}
  double width() const { return h - l; }
  double mid() const { return (l + h) * .5; }
  bool empty() const { return l > h; }
  bool zero() const { return l <= 0 && h >= 0; }
  double mag() const { return max(fabs(l), fabs(h)); }
  I child(int i) const { return i ? I(mid(), h) : I(l, mid()); }
};
const double eps = 0x1p-49;
inline double dn(double x) { return x - (fabs(x) + 1) * eps; }
inline double up(double x) { return x + (fabs(x) + 1) * eps; }
inline I hull(double a, double b) {
  assert(std::isfinite(a) && std::isfinite(b));
  return {dn(a), up(b)};
}
inline I operator+(I x, I y) { return hull(x.l + y.l, x.h + y.h); }
inline I operator-(I x, I y) { return hull(x.l - y.h, x.h - y.l); }
inline I operator-(I x) { return {-x.h, -x.l}; }
inline I operator*(I x, I y) {
  double a = x.l * y.l, b = x.l * y.h, c = x.h * y.l, d = x.h * y.h;
  return hull(min(min(a, b), min(c, d)), max(max(a, b), max(c, d)));
}
inline I operator/(I x, I y) {
  assert(!y.zero());
  return x * hull(1 / y.h, 1 / y.l);
}
inline I meet(I x, I y) { return {max(x.l, y.l), min(x.h, y.h)}; }
inline bool overlap(I x, I y) { return x.h >= y.l && x.l <= y.h; }
inline I ball(double e) { return {-e, e}; }
inline I root(I x) {
  assert(x.l > 0);
  return hull(sqrt(x.l), sqrt(x.h));
}
// Magnitudes of real eigenvalue, real and imaginary parts of the pair,
// squared modulus of the pair, h and row 1 of the real spectral projector.
struct Real {
  I r, a, u, L, h, lx, ly, lz;
};

void join(I &a, I b) { a = {min(a.l, b.l), max(a.h, b.h)}; }
struct Physics {
  I beta, alpha, h0, h1, offset, k, b, L, rho, k0, m0;
  Real in, out;
  Real get(bool outer) {
    I h = outer ? h1 : h0;
    auto poly = [&](I x) { return (x + h) * (x * x + x + beta) - alpha * x; };
    // Endpoint signs bracket a root. Seven interval Newton steps enclose it.
    I dom = outer ? I(-4, -3.9) : I(2.16, 2.27);
    assert(poly(dom.l).h < 0 && poly(dom.h).l > 0);
    for (int j = 0; j < 7; j++) {
      I mid(dom.mid());
      I der = 3 * dom * dom + 2 * (1 + h) * dom + h + beta - alpha;
      dom = meet(dom, mid - poly(mid) / der);
      assert(!dom.empty());
    }
    I r = outer ? -dom : dom;
    I a = (outer ? r - 1 - h : r + 1 + h) / 2;
    I L = -h * beta / dom, u = root(L - a * a);
    I der = (r + a) * (r + a) + u * u;
    I lx = (dom * dom + dom + beta) / der, ly = alpha * dom / der,
      lz = alpha / der;
    return {r, a, u, L, h, lx, ly, lz};
  }
  Physics(I B, I A, I H0, I H1)
      : beta(B), alpha(A), h0(H0), h1(H1), offset(-H0 / H1) {
    in = get(false);
    out = get(true);
    auto i = in, o = out;
    // On the inward section the inner mode is U = k - b*w - L*c.
    rho = meet((1 + offset) * (o.lx - o.lz), (h1 - h0) * o.lx / o.r);
    L = i.lz / o.lz;
    k = i.lx + i.ly * h0 / alpha + L * (rho - o.lx - o.ly * h0 / alpha);
    b = (i.r + o.r) / ((i.r + i.a) * (i.r + i.a) + i.u * i.u);
    k = meet(k, b * (i.r - o.r + 1 + h0) + L * rho);
    assert(rho.h < 1 && b.l > 0 && rho.l > 0);
    for (auto mode : {in, out}) {
      assert(mode.r.h < 4 && mode.r.l > 2 && mode.a.h < 1 && mode.a.l > 0);
      assert(mode.u.l > 2.5 && mode.L.h < 16);
    }
    assert(out.a.h < .2);
    // Ratios k/b and m/b evaluated before parameter hulling.
    k0 = -h0 * beta / (i.r * o.r);
    m0 = ((o.r + o.a) * (o.r + o.a) + o.u * o.u) / (i.r + o.r);
    k = meet(k, k0 * b);
    L = meet(L, m0 * b);
    assert(!L.empty() && !k.empty() && !rho.empty());
  }
  static Physics cover(I B, I A, I H0, I H1, int n = 5) {
    auto part = [&](I x, int j) {
      return meet(x, x.l + (I(x.h) - x.l) * I(j, j + 1) / n);
    };
    // Hull the enclosures on a covering grid of n^4 subboxes.
    Physics p(part(B, 0), part(A, 0), part(H0, 0), part(H1, 0));
    for (int q = 0; q < n; q++)
      for (int r = 0; r < n; r++)
        for (int i = 0; i < n; i++)
          for (int j = 0; j < n; j++) {
            Physics f(part(B, q), part(A, r), part(H0, i), part(H1, j));
            auto merge = [](Real &d, Real e) {
              join(d.r, e.r);
              join(d.a, e.a);
              join(d.u, e.u);
              join(d.L, e.L);
              join(d.h, e.h);
              join(d.lx, e.lx);
              join(d.ly, e.ly);
              join(d.lz, e.lz);
            };
            merge(p.in, f.in);
            merge(p.out, f.out);
            join(p.beta, f.beta);
            join(p.alpha, f.alpha);
            join(p.h0, f.h0);
            join(p.h1, f.h1);
            join(p.offset, f.offset);
            join(p.k, f.k);
            join(p.b, f.b);
            join(p.L, f.L);
            join(p.rho, f.rho);
            join(p.k0, f.k0);
            join(p.m0, f.m0);
          }
    return p;
  }
};
// Normalized first differences for exp(-r x), exp(A x) cos(u x), exp(A x) sin(u
// x)/u.
struct Func {
  I B, C, S, B1, C1, S1;
};
Func fun(I x, const Real &p, bool outer) {
  I r = p.r, A = outer ? p.a : -p.a, u = p.u;
  // F=(exp(Ax) cos(ux)-1)/x, G=exp(Ax) sin(ux)/(ux), H=(exp(-rx)-1)/x.
  I t = x;
  int n = 0;
  while (t.h > .14) {
    n++;
    t = {t.l * .5, t.h * .5};
  }
  I f = A, g = 1, h = -r, fv = f, gv = g, hv = h;
  for (int j = 2; j <= 17; j++) {
    I df = t / j;
    I tmp = (A * fv - u * u * gv) * df;
    gv = (fv + A * gv) * df;
    fv = tmp;
    hv = -r * hv * df;
    f = f + fv;
    g = g + gv;
    h = h + hv;
  }
  f = f + ball(1e-14);
  g = g + ball(1e-14);
  h = h + ball(1e-14);
  I B = 1 + t * h, C = 1 + t * f, S = t * g;
  for (int j = 0; j < n; j++) {
    I fn = (f * (1 + C) - u * u * S * g) / 2;
    g = C * g;
    f = fn;
    h = h * (1 + B) / 2;
    I cn = C * C - u * u * S * S;
    S = 2 * C * S;
    C = cn;
    B = B * B;
  }
  return {B, C, S, h, f, g};
}
// Mean value enclosures from the midpoint of the duration interval.

Func calc(I x, const Real &p, bool outer) {
  Real q = p;
  q.r = p.r.mid();
  q.u = p.u.mid();
  q.a = p.a.mid();
  Func f = fun(x.mid(), q, outer);
  I r = p.r, A = outer ? p.a : -p.a, u = p.u;
  I e = outer ? (x.h < 3 ? I(2) : I(3)) : I(1);
  I z = ball((x - x.mid()).mag()), dr = (r - q.r), du = u - q.u,
    da = A - (outer ? q.a : -q.a);
  I da0 = da * x.mid(), du0 = du * x.mid(), dr0 = dr * x.mid();
  // Extend from the midpoint rates at fixed time, differentiating
  // B, C and u*S. Keep a bound on every intermediate point.
  I Bp = meet(f.B + ball(dr0.mag()), I(0, 1));
  if (dr0.mag() < .1)
    Bp = meet(Bp, f.B * I(.5, 2));
  Bp = meet(Bp, f.B - dr0 * Bp);
  I Cp = meet(f.C + e * ball((I(da0.mag()) + I(du0.mag())).h), ball(e.h));
  I Sp = meet((q.u * f.S + e * ball((I(da0.mag()) + I(du0.mag())).h)) / u,
              ball((e / u).h));
  for (int j = 0; j < 2; j++) {
    Cp = meet(Cp, f.C + da0 * Cp - du0 * u * Sp);
    Sp = meet(Sp, (q.u * f.S + da0 * u * Sp + du0 * Cp) / u);
  }
  // Extend from the time midpoint for the full range of rates.
  I B = meet(Bp + z * r, I(0, 1));
  if (z.h < .1)
    B = meet(B, Bp * I(.5, 2));
  B = meet(B, Bp - z * r * B);
  I C = meet(Cp + z * e * (u + (outer ? A : -A)), ball(e.h));
  I S = meet(Sp + z * e * (1 + (outer ? A : -A) / u), ball((e / u).h));
  for (int j = 0; j < 2; j++) {
    C = meet(C, Cp + z * (A * C - u * u * S));
    S = meet(S, Sp + z * (C + A * S));
  }
  I B1 = f.B1 - dr * Bp + z * r * r / 2,
    C1 = f.C1 + da * Cp - du * u * Sp + z * e * p.L / 2,
    S1 = (q.u * f.S1 + da * u * Sp + du * Cp) / u + z * e * p.L / (2 * u);
  if (x.l > 0) {
    B1 = meet(B1, (B - 1) / x);
    C1 = meet(C1, (C - 1) / x);
    S1 = meet(S1, S / x);
  }
  return {B, C, S, B1, C1, S1};
}
// Input section (w,c), inner duration s, opposite-side outward (v,d),
// outer duration t, next inward (W,P).
struct Data {
  I s, c, t, w, v, d, W, P;
};
struct Cover {
  Physics p;
  std::vector<Func> F, G;
  std::map<std::pair<double, double>, Func> grids[2];
  Func tab(I x, const Real &p, bool outer) {
    auto &cache = grids[outer];
    auto [it, flag] = cache.try_emplace(std::pair(x.l, x.h));
    if (flag)
      it->second = calc(x, p, outer);
    return it->second;
  }
  Cover(I beta, I alpha, I h0, I h1) : p(Physics::cover(beta, alpha, h0, h1)) {
    for (int i = 0; i < 41; i++) {
      F.push_back(calc(i / 8., p.in, false));
      G.push_back(calc(i / 8., p.out, true));
    }
  }
  // Zero means no usable bound. Otherwise the cone is preserved and
  // the absolute first component grows by at least the returned factor.
  double cone(const Data &q) {
    if (q.W.l <= 0 || q.s.h > 3 || q.t.h > 5 || tab(q.s, p.in, false).B.l <= 0)
      return 0;
    auto i = p.in, o = p.out;
    auto f = tab(q.s, i, false), g = tab(q.t, o, true);
    auto derivative = [&](I dw, I dc) {
      I u = -p.b * dw - p.L * dc;
      I delta = u / f.B;
      I X = u * (1 / f.B - f.C - (i.r + i.a) * f.S) - dw * f.S;
      I V = u * (i.r * (1 / f.B - f.C + i.a * f.S) + i.L * f.S) -
            dw * (f.C - i.a * f.S);
      // Express the variation in the signed exterior coordinates.
      I u1 = -(delta - (p.k - p.L * p.rho) * X - p.b * V) / p.L;
      I v = -(V - (o.h - i.h) * X);
      I M = -X - u1, N = v + o.r * u1;
      I Xf = u1 * g.B + M * g.C + (N - o.a * M) * g.S;
      I Vf = -o.r * u1 * g.B - o.L * g.S * M + (g.C + o.a * g.S) * N;
      // Project along the field to the next inward section.
      I cw = -Vf - (-2 * o.a + (o.L * p.offset -
                                ((o.r + o.a) * (o.r + o.a) + o.u * o.u) * q.P) /
                                   q.W) *
                       Xf;
      I cc = -u1 * g.B - o.r * q.P * Xf / q.W;
      return std::pair<I, I>(cw, cc);
    };
    auto L = derivative(1, 0), R = derivative(0, 1);
    I slope(-.012, .012);
    I df = L.first + R.first * slope;
    I dg = L.second + R.second * slope;
    double gain = max(df.l, -df.h);
    if (gain <= 0 || dg.mag() > (gain * I(.012)).l)
      return 0;
    return gain;
  }
  bool inner(Data &q) {
    auto [s, c] = std::pair(q.s, q.c);
    assert(s.l > 0);
    auto [B, C, S, B1, C1, S1] = tab(s, p.in, false);
    auto [r, a, u, L, h, lx, ly, lz] = p.in;
    I b = p.b, k = p.k, m = p.L, cc = k - m * c, cc0 = p.k0 - p.m0 * c;
    // D = (1-B(C+(a+r-1/b)S))/s
    I D = -B1 - B * (C1 + (a + r - 1 / b) * S1);
    if (s.l > 0)
      D = meet(D, (1 - B * (C + (a + r - 1 / b) * S)) / s);
    // Indeterminate division must retain the entire candidate.
    if (D.l <= 0) {
      q.w = q.v = I(0, 940);
      q.d = I(0, 2);
      return true;
    }

    I N = I(2) / s + (C1 + (a - cc0) * S1);
    I Q = N / D;
    I U = -B * Q;
    I w = meet((cc - U) / b, cc0 - U / b);
    // Redundant algebraic forms give tighter intersections.
    I D0 = -B1 - B * (C1 + (a + r) * S1);
    I w0 = (cc * D0 + B * (I(2) / s + C1 + a * S1)) / (b * D);
    w = meet(meet(w, w0), {0, 940});
    if (w.empty())
      return false;
    U = meet(U, cc - b * w);
    I v = r * Q - ((U - 1) * L * S + (C - a * S) * (-w - r * U));
    I d = (k + b * v - Q) / m;
    I factor = (b * r - 1) * (1 - B * (C - a * S)) + b * B * L * S;
    d = meet(d, (k + (b * L * S + (C - a * S) * cc) + factor * Q) / m);
    d = meet(d, (p.k0 + L * S + (C - a * S) * cc0 +
                 ((r - 1 / b) * (1 - B * (C - a * S)) + B * L * S) * Q) /
                    p.m0);
    I decay = tab(s, p.out, true).B;
    d = meet(d, decay * (2 * p.rho - c) + 2 * p.rho * (1 - decay) * I(0, 1));
    d = meet(d, I(0, 2));
    v = meet(meet(v, (Q - k + m * d) / b), {0, 940});
    if (v.empty() || d.empty())
      return false;
    // A positive velocity is impossible in a monotone middle flight.
    for (int i = 1; i <= 8 * s.l; i++) {
      auto z = F.at(i);
      I x = U / z.B + (1 - U) * z.C + (a * (1 - U) - w - r * U) * z.S;
      if (!overlap(x, {-1, 1}))
        return false;
      I vel = r * U / z.B + (U - 1) * L * z.S + (z.C - a * z.S) * (-w - r * U);
      if (vel.l > 0)
        return false;
    }
    q.w = w;
    q.v = v;
    q.d = d;
    return true;
  }
  bool outer(Data &q) {
    I v = q.v, d = q.d, t = q.t;
    auto [r, a, u, L, h, lx, ly, lz] = p.out;
    auto [B, C, S, B1, C1, S1] = tab(t, p.out, true);
    I e = (r + a) * d - a * p.offset;
    // Residual divided by t, extended continuously to t=0.
    I dx = -d * B1 + (d - p.offset) * C1 + (v - e) * S1;
    if (!dx.zero())
      return false;
    if (!S1.zero()) {
      v = meet(v, e + (d * B1 - (d - p.offset) * C1) / S1);
      if (v.empty())
        return false;
    }
    I P = d * B;
    I W = -r * P + L * S * (d - p.offset) - (C + a * S) * (v - r * d);
    W = meet(W, {0, 940});
    if (W.empty())
      return false;
    // After a descent the exterior voltage cannot rise again.
    bool descending = false;
    for (int i = 1; i <= 8 * t.l; i++) {
      auto z = G.at(i);
      I x = 1 + p.offset - d * z.B + (d - p.offset) * z.C + (v - e) * z.S;
      if (x.h < 1)
        return false;
      I vel = r * d * z.B - L * z.S * (d - p.offset) +
              (z.C + a * z.S) * (v - r * d);
      if (vel.h < 0)
        descending = true;
      if (descending && vel.l > 0)
        return false;
    }
    q.W = W;
    q.P = P;
    q.v = v;
    return true;
  }
};

struct Task {
  Cover g;
  int count = 0, maxdepth = 0, pass = 0;
  double least_gain = std::numeric_limits<double>::infinity();
  Task(I beta, I alpha, I h0, I h1) : g(beta, alpha, h0, h1) {}
  bool test(Data q, int depth) {
    count++;
    maxdepth = max(maxdepth, depth);
    if (!g.inner(q))
      return true;
    if (!g.outer(q))
      return true;
    // Lower bound on successor speed already proved, then the new
    // lower bound on input speed and upper bound on successor deficit.
    constexpr double inW[] = {0, 0, 0, 1.52, 1.65, 1.8, 2.1, 2.5};
    constexpr double outW[] = {0, 0, 1.52, 1.65, 1.8, 2.1, 2.5, 2.5};
    constexpr double outC[] = {0, .125, .125, .08, .08, .08, .08, .08};
    if (q.W.h < inW[pass])
      return true;
    if (pass < 7 && q.w.l >= outW[pass] && q.P.h <= outC[pass])
      return true;
    if (pass == 7) {
      q.W = meet(q.W, I(2.5, 940));
      q.P = meet(q.P, I(0, .08));
      q.w = meet(q.w, I(2.5, 940));
      if (q.W.empty() || q.P.empty() || q.w.empty())
        return true;
      double gain = g.cone(q);
      if (gain > 1.0078125) {
        least_gain = min(least_gain, gain);
        return true;
      }
    }
    if (depth > 36 || count > 125000) {
      fprintf(stderr,
              "failed: s=[%g,%g] c=[%g,%g] t=[%g,%g] w=[%g,%g] v=[%g,%g] "
              "d=[%g,%g] W=[%g,%g] P=[%g,%g] gain=%.3g\n",
              q.s.l, q.s.h, q.c.l, q.c.h, q.t.l, q.t.h, q.w.l, q.w.h, q.v.l,
              q.v.h, q.d.l, q.d.h, q.W.l, q.W.h, q.P.l, q.P.h, g.cone(q));
      return false;
    }
    I *x = &q.t;
    if (q.s.width() > .5 * q.s.l || q.s.width() > x->width())
      x = &q.s;
    if (q.c.width() > 5 * x->width() && q.s.width() < .5 * q.s.l)
      x = &q.c;
    I save = *x;
    for (int j = 0; j < 2; j++) {
      *x = save.child(j);
      if (!test(q, depth + 1))
        return false;
    }
    return true;
  }
  bool solve(int task) {
    pass = task;
    Data q{};
    q.s = {1. / 512, 4.875};
    q.c = {0, pass == 1 ? 2. : pass <= 3 ? .125 : .08};
    q.t = {0, 4.875};
    return test(q, 0);
  }
};
int main(int argc, char **argv) {
  assert(std::fegetround() == FE_TONEAREST);
  constexpr int B = 35, A = 2, H = 2, J = 2, number = B * A * H * J;
  int start = 0, end = number;
  if (argc == 2) {
    const char *last = argv[1] + std::strlen(argv[1]);
    auto res = std::from_chars(argv[1], last, start);
    if (res.ec != std::errc{} || res.ptr != last || start < 0 ||
        start >= number) {
      std::fprintf(stderr, "Expected a box number between 0 and %d.\n",
                   number - 1);
      return 2;
    }
    end = start + 1;
  } else if (argc != 1) {
    std::fprintf(stderr, "Usage: %s [box]\n", argv[0]);
    return 2;
  }
  std::puts("box,stage,certified,cells,max_depth,gain_lower_bound");
  for (int k = start; k < end; k++) {
    int bi = k % B, ai = k / B % A, hi = k / B / A % H, ji = k / B / A / H % J;
    I beta = 14 + I(7) * I(bi, bi + 1) / (10. * B),
      alpha = 9 + I(15) * I(ai, ai + 1) / (1000. * A),
      h0 = -I(13) / 10 + I(3) * I(hi, hi + 1) / (100. * H),
      h1 = I(257) / 100 + I(ji, ji + 1) / (100. * J);
    Task task(beta, alpha, h0, h1);
    for (int j = 1; j <= 7; j++) {
      task.count = task.maxdepth = 0;
      bool ok = task.solve(j);
      std::printf("%d,%d,%d,%d,%d,", k, j, ok, task.count, task.maxdepth);
      if (ok && j == 7 && std::isfinite(task.least_gain))
        std::printf("%.17g", task.least_gain);
      std::putchar('\n');
      std::fflush(stdout);
      if (!ok)
        return 1;
    }
  }
  return 0;
}

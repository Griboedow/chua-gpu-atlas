// Interval proof for the two equilibrium voltage levels in the full atlas box.
// See results/chua-rotation/README.md for the statement, proof and replay.
// Section enclosures extend those of chua_census and chua_alternation.
#if defined(NDEBUG) || defined(__FAST_MATH__)
#error "Interval checks require assertions and strict IEEE arithmetic."
#endif
#include <algorithm>
#include <array>
#include <cassert>
#include <cfenv>
#include <cfloat>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <map>
#include <vector>

#include <limits>

#include <utility>
static_assert(std::numeric_limits<double>::is_iec559 && DBL_MANT_DIG == 53 && FLT_EVAL_METHOD == 0);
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
  I beta, alpha, h0, h1, half, k, b, L, rho, k0, m0;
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
    I lx = (dom * dom + dom + beta) / der, ly = alpha * dom / der, lz = alpha / der;
    return {r, a, u, L, h, lx, ly, lz};
  }
  Physics(I B, I A, I H0, I H1) : beta(B), alpha(A), h0(H0), h1(H1), half(-H0 / H1) {
    in = get(false);
    out = get(true);
    auto i = in, o = out;
    // On the inward section the inner mode is U = k - b*w - L*c.
    rho = meet((1 + half) * (o.lx - o.lz), (h1 - h0) * o.lx / o.r);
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
    k0 = -h0 * beta / (i.r * o.r);
    m0 = ((o.r + o.a) * (o.r + o.a) + o.u * o.u) / (i.r + o.r);
    k = meet(k, k0 * b);
    L = meet(L, m0 * b);
  }
  static Physics cover(I B, I A, I H0, I H1, int n) {
    auto part = [&](I x, int j) { return meet(x, x.l + (I(x.h) - x.l) * I(j, j + 1) / n); };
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
            join(p.half, f.half);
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
// Normalized first differences for exp(-r x), exp(A x) cos(u x), exp(A x) sin(u x)/u.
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
  assert(!outer || x.h < 3);
  I e = outer ? I(2) : I(1);
  I z = ball((x - x.mid()).mag()), dr = (r - q.r), du = u - q.u, da = A - (outer ? q.a : -q.a);
  I da0 = da * x.mid(), du0 = du * x.mid(), dr0 = dr * x.mid();
  I Bp = meet(f.B + ball(dr0.mag()), I(0, 1));
  if (dr0.mag() < .5)
    Bp = meet(Bp, f.B * I(.5, 2));
  Bp = meet(Bp, f.B - dr0 * Bp);
  I Cp = meet(f.C + e * ball((I(da0.mag()) + I(du0.mag())).h), ball(e.h));
  I Sp = meet((q.u * f.S + e * ball((I(da0.mag()) + I(du0.mag())).h)) / u, ball((e / u).h));
  for (int j = 0; j < 2; j++) {
    Cp = meet(Cp, f.C + da0 * Cp - du0 * u * Sp);
    Sp = meet(Sp, (q.u * f.S + da0 * u * Sp + du0 * Cp) / u);
  }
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
  I B1 = f.B1 - dr * Bp + z * r * r / 2, C1 = f.C1 + da * Cp - du * u * Sp + z * e * p.L / 2,
    S1 = (q.u * f.S1 + da * u * Sp + du * Cp) / u + z * e * p.L / (2 * u);
  if (x.l > 0) {
    B1 = meet(B1, (B - 1) / x);
    C1 = meet(C1, (C - 1) / x);
    S1 = meet(S1, S / x);
  }
  return {B, C, S, B1, C1, S1};
}
// Input section (w,c), inner duration s, sign sg, outward (v,d),
// outer duration t, next inward (W,P), all normalized by odd symmetry.
struct Data {
  I s, c, t, w, v, d, W, P;
  int sg;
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
  Cover(I B, I A, I H0, I H1) : p(Physics::cover(B, A, H0, H1, 3)) {
    assert(p.out.a.h <= .2 && p.out.u.h < 3.13 && p.out.u.l > 2.97);
    assert(p.in.a.l > .93);
    for (int i = 0; i <= 24; i++) {
      F.push_back(calc(i / 4., p.in, false));
      if (i <= 18)
        G.push_back(calc(i / 8., p.out, true));
    }
  }
  bool inner(Data &q) {
    auto [s, c] = std::pair(q.s, q.c);
    assert(q.sg > 0 || s.l > 0);
    I sig = q.sg;
    auto [B, C, S, B1, C1, S1] = tab(s, p.in, false);
    // In the last slab, s is a dummy denominator. Replace B,C,S by bounds for every duration >=7.
    bool tail = s.l >= 7.0;
    if (tail) {
      B = I(0, 1e-6);
      C = ball(.003);
      S = ball(.0012);
      B1 = (B - 1) / s;
      C1 = (C - 1) / s;
      S1 = S / s;
    }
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

    I N = (q.sg < 0 ? I(2) / s : I(0)) - sig * (C1 + (a - cc0) * S1);
    I Q = N / D;
    I Dn = 1 - B * (C + (a + r - 1 / b) * S);
    if (Dn.l > 0)
      Q = meet(Q, (1 - sig * (C + (a - cc0) * S)) / Dn);
    I U = sig * B * Q;
    I w = meet((cc - U) / b, cc0 - U / b);
    // Redundant algebraic forms give tighter intersections.
    I D0 = -B1 - B * (C1 + (a + r) * S1);
    I w0 = (cc * D0 + B * ((q.sg < 0 ? I(2) / s : I(0)) + C1 + a * S1)) / (b * D);
    w = meet(meet(w, w0), {0, 940});
    if (w.empty())
      return false;
    U = meet(U, cc - b * w);
    I v = r * Q + sig * ((U - 1) * L * S + (C - a * S) * (-w - r * U));
    I d = (k + b * v - Q) / m;
    I factor = (b * r - 1) * (1 - B * (C - a * S)) + b * B * L * S;
    d = meet(d, (k - sig * (b * L * S + (C - a * S) * cc) + factor * Q) / m);
    d = meet(d, (p.k0 - sig * (L * S + (C - a * S) * cc0) +
                 ((r - 1 / b) * (1 - B * (C - a * S)) + B * L * S) * Q) /
                    p.m0);
    I decay = tail ? I(0, 1e-9) : (s.l >= 2.5 ? I(0, .0001) : tab(s, p.out, true).B);
    d = meet(d, decay * (q.sg > 0 ? c : 2 * p.rho - c) + 2 * p.rho * (1 - decay) * I(0, 1));
    d = meet(d, I(0, 2));
    v = meet(meet(v, (Q - k + m * d) / b), {0, 940});
    v = meet(v, Q / b - p.k0 + p.m0 * d);
    if (v.empty() || d.empty())
      return false;
    if (s.h > 1.5) {
      for (int i = 1; i <= min(24, int(4 * s.l)); i++) {
        auto z = F[i];
        I x = U / z.B + (1 - U) * z.C + (a * (1 - U) - w - r * U) * z.S;
        if (!overlap(x, {-1, 1}))
          return false;
      }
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
    I e = (r + a) * d - a * p.half;
    if ((C + a * S).l >= 0 && (r * d * (B1 - C1 - a * S1) + L * S1 * (p.half - d)).l > 0)
      return false;
    // Residual divided by t, extended continuously to t=0.
    I dx = -d * B1 + (d - p.half) * C1 + (v - e) * S1;
    if (!dx.zero())
      return false;
    if (!S1.zero()) {
      v = meet(v, e + (d * B1 - (d - p.half) * C1) / S1);
      if (v.empty())
        return false;
    }
    I P = d * B;
    I W = -r * P + L * S * (d - p.half) - (C + a * S) * (v - r * d);
    W = meet(W, {0, 940});
    auto sq = [](I x) {
      auto y = x * x;
      return I(max(0., y.l), y.h);
    };
    // W = -r P - a(P-l) ± sqrt(h)
    I z = 2 * a * t;
    assert(z.h < 1);
    I e2 = 1 + z * (1 + z * (1 + z * (1 + z * (1 + z * I(1, 3) / 5) / 4) / 3) / 2);
    I hh = (sq(u * (d - p.half)) + sq(v - e)) * e2 - sq(u * (P - p.half));
    if (hh.h < 0)
      return false;
    W = meet(W, -r * P - a * (P - p.half) + ball(root(I(max(hh.h, 1e-10))).h));
    if (!S.zero())
      W = meet(W, -r * P - a * (P - p.half) + ((d - p.half) * e2 - C * (P - p.half)) / S);
    if (W.empty())
      return false;
    for (int i = 1; i <= 8 * t.l; i++) {
      auto z = G[i];
      I x = 1 + p.half - d * z.B + (d - p.half) * z.C + (v - e) * z.S;
      if (x.h < 1)
        return false;
    }
    q.W = W;
    q.P = P;
    q.v = v;
    return true;
  }
  static constexpr double cap = .0625, speed = 2.4375, kappa = 4.5;
  long calls = 0, times = 0;
  // Mode 0: exclude nondecrease at maximal deficit >= cap.
  // Mode 1: a large output forces a large input and simple alternation.
  // Mode 2: small inputs force transverse crossings and a positive sample.
  int failure = 0;
  bool monotone(Data q) {
    auto [r, a, u, L, h, lx, ly, lz] = p.in;
    I U = p.k - p.b * q.w - p.L * q.c;
    if (q.sg != -1 || q.s.h > .7 || U.h >= 0)
      return false;
    for (int i = 0; i < 8; i++) {
      Func z = tab(I(q.s.h * i / 8, q.s.h * (i + 1) / 8), p.in, false);
      I n = -q.w - r * U;
      I vel = r * U / z.B + (U - 1) * L * z.S + (z.C - a * z.S) * n;
      if (vel.h >= 0)
        return false;
    }
    return true;
  }
  bool detect(Data q, I t, int level, bool &reached, int mode) {
    ++times;
    auto [r, a, u, L, h, lx, ly, lz] = p.out;
    auto [B, C, S, B1, C1, S1] = tab(t, p.out, true);
    I d = q.d, v = q.v, M = d - p.half, N = v - r * d;
    I m = -d * B + M * C + (N - a * M) * S;
    I vel = r * d * B - L * S * M + (C + a * S) * N;
    if (t.h < .08) {
      I acc = -r * r * d * B - L * (C + a * S) * M + (2 * a * C + (a * a - u * u) * S) * N;
      if ((t.l == 0 && acc.l > 0) || vel.l > 0)
        return true;
    }
    if (mode == 2) {
      if (m.l > 0)
        reached = true;
      if (!m.zero() || !vel.zero())
        return true;
      failure = 2;
    } else {
      q.t = t;
      if (!outer(q))
        return true;
      if (mode == 0) {
        if (q.P.h < cap || q.P.h < q.c.l)
          return true;
        failure = 1;
      } else {
        bool low = (q.w + kappa * q.c).l <= speed;
        if ((q.W + kappa * q.P).h < speed)
          return true;
        if (!low && (t.h < .99 || (t.h < 1.2 && (S.l > 0 || (q.v - r * q.d).l > 0))) && monotone(q))
          return true;
        failure = 3;
      }
    }
    if (level == 0)
      return false;
    return detect(q, t.child(0), level - 1, reached, mode) &&
           detect(q, t.child(1), level - 1, reached, mode);
  }
  bool prove(Data q, int mode) {
    if (!inner(q))
      return true;
    if (mode == 0 && q.sg > 0 && q.s.h < .0625) {
      auto [r, a, u, L, h, lx, ly, lz] = p.in;
      I U = p.k - p.b * q.w - p.L * q.c;
      auto f = tab(I(0, q.s.h), p.in, false);
      I vel = r * U / f.B + (U - 1) * L * f.S + (f.C - a * f.S) * (-q.w - r * U);
      if ((q.s * I(vel.mag())).h < cap)
        return true;
    }
    if (mode == 2) {
      if ((q.w + kappa * q.c).l > speed)
        return true;
      auto [r, a, u, L, h, lx, ly, lz] = p.out;
      I d = q.d, M = d - p.half, N = (q.v - r * d - a * M) / u;

      // Even if we truncate a middle flight at a touch, an endpoint with
      // zero velocity must have nonpositive signed acceleration there.
      I rest_acceleration = -r * r * d - L * M - 2 * a * r * d;
      if (q.v.l <= 0 && rest_acceleration.l <= 0) {
        failure = 7;
        return false;
      }
      if (!(M.l > .02 || M.h < -.02 || N.l > .02 || N.h < -.02)) {
        failure = 4;
        return false;
      }
      // After 2, the amplitude bound above excludes tangencies analytically.
      // Before then check every time interval, and obtain a positive sample before return.
      bool reached = false;
      for (int i = 0; i < 64; i++) {
        I t(i / 32., (i + 1) / 32.);
        auto z = tab(t, p.out, true);
        I m = -d * z.B + M * z.C + u * N * z.S;
        if (m.l > 0)
          reached = true;
        if (!reached) {
          // No termination with no positive sample.

          Data temp = q;
          temp.t = t;
          I N0 = q.v - r * d;
          I acc = -r * r * d * z.B - L * (z.C + a * z.S) * M +
                  (2 * a * z.C + (a * a - u * u) * z.S) * N0;
          if (!(i == 0 && acc.l > 0) && outer(temp)) {
            failure = 5;
            return false;
          }
        }
        if (m.zero() && !detect(q, t, 4, reached, 2))
          return false;
      }
      if (!reached) {
        failure = 6;
        return false;
      }
    } else {
      int n = mode == 0 ? 8 : 18;
      bool dummy = false;
      for (int i = 0; i < n; ++i) {
        I t(i / 8., (i + 1) / 8.);
        if (!detect(q, t, 6, dummy, mode))
          return false;
      }
    }
    return true;
  }
  std::vector<Data> remaining;
  int maxdepth = 0;
  void recurse(Data q, int mode, int depth = 0) {
    calls++;

    if (prove(q, mode))
      return;
    if (depth >= maxdepth) {
      remaining.push_back(q);
      return;
    }
    Data x = q, y = q;
    if (q.s.width() > 1.5 * q.c.width() && q.s.l < 7.) {
      x.s = q.s.child(0);
      y.s = q.s.child(1);
    } else {
      x.c = q.c.child(0);
      y.c = q.c.child(1);
    }
    recurse(x, mode, depth + 1);
    recurse(y, mode, depth + 1);
  }
};
using Domain = std::array<I, 4>;
long tcalls = 0, ttimes = 0, boxes = 0;
int md = 0;
void run(const Domain &z, const std::vector<Data> &items, int mode, int depth = 0) {
  boxes++;
  md = max(md, depth);
  Cover g(14 + I(7) * z[0] / 10., 9 + I(15) * z[1] / 1000., -I(13) / 10 + I(3) * z[2] / 100.,
          I(257) / 100 + I(1) * z[3] / 100.);
  g.maxdepth = depth == 0 ? 5 : 1;
  for (auto i : items)
    g.recurse(i, mode);
  tcalls += g.calls;
  ttimes += g.times;
  if (g.remaining.empty())
    return;
  if (depth >= 16) {
    Data q = g.remaining.front(), r = q;
    g.prove(q, mode);
    g.inner(r);
    printf("failed %d sign %d s %.9g %.9g c %.9g %.9g w %.8g %.8g v %.8g %.8g d %.8g %.8g\n",
           g.failure, q.sg, q.s.l, q.s.h, q.c.l, q.c.h, r.w.l, r.w.h, r.v.l, r.v.h, r.d.l, r.d.h);
    for (auto h : z)
      printf(" %.9f", h.l);
    puts("");
    exit(1);
  }
  double best = 0;
  int b = 0;
  for (int i = 0; i < 4; i++) {
    double score = z[i].width() * std::array<double, 4>{24, 1.5, 8, 2.5}[i];
    if (score > best) {
      best = score;
      b = i;
    }
  }
  for (int j : {0, 1}) {
    auto a = z;
    a[b] = z[b].child(j);
    run(a, g.remaining, mode, depth + 1);
  }
}
#ifndef CHUA_ROTATION_LIBRARY
int main() {
  assert(std::fegetround() == FE_TONEAREST);
  puts("mode,parameter_boxes,section_boxes,time_tests,max_parameter_depth");
  for (int mode = 0; mode < 3; mode++) {
    tcalls = ttimes = boxes = 0;
    md = 0;
    std::vector<Data> inputs;
    for (int sig : {1, -1}) {
      for (int j = 0; j <= 56; j++) {
        Data q{};
        q.sg = sig;
        q.s = I(j == 0 && sig < 0 ? 1. / 512 : j / 8., (j + 1) / 8.);
        q.c = I(0, mode == 0 ? 2 : Cover::cap);
        inputs.push_back(q);
      }
    }
    for (int i = 0; i < 8; i++) {
      run(Domain{I(i, i + 1) / 8, I(0, 1), I(0, 1), I(0, 1)}, inputs, mode);
    }
    printf("%d,%ld,%ld,%ld,%d\n", mode, boxes, tcalls, ttimes, md);
    fflush(stdout);
  }
}
#endif

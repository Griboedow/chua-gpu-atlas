// Computer-assisted exclusion of stable periodic orbits with K <= 2.
// For the proof, hypotheses and build flags see results/chua-census/README.md.
#if defined(NDEBUG) || defined(__FAST_MATH__)
#error "Interval checks require assertions and strict IEEE arithmetic."
#endif
#include <algorithm>
#include <array>
#include <cassert>
#include <cfenv>
#include <cfloat>
#include <charconv>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <map>
#include <vector>

#include <limits>

#include <string>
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
struct Physics {
  I beta, k, b, L, rho;
  Real in, out;
  Real get(bool outer) {
    I h = I(outer ? 18 : -9) / 7;
    auto poly = [&](I x) { return (x + h) * (x * x + x + beta) - 9 * x; };
    // Endpoint signs bracket a root. Seven interval Newton steps enclose it.
    I dom = outer ? I(-4, -3.9) : I(2.16, 2.27);
    assert(poly(dom.l).h < 0 && poly(dom.h).l > 0);
    for (int j = 0; j < 7; j++) {
      I mid(dom.mid());
      I der = 3 * dom * dom + 2 * (1 + h) * dom + h + beta - 9;
      dom = meet(dom, mid - poly(mid) / der);
      assert(!dom.empty());
    }
    I r = outer ? -dom : dom;
    I a = (outer ? r - 1 - h : r + 1 + h) / 2;
    I L = -h * beta / dom, u = root(L - a * a);
    I der = (r + a) * (r + a) + u * u;
    I lx = (dom * dom + dom + beta) / der, ly = 9 * dom / der, lz = I(9) / der;
    return {r, a, u, L, h, lx, ly, lz};
  }
  Physics(I B) : beta(B) {
    in = get(false);
    out = get(true);
    auto i = in, o = out;
    // On the inward section the inner mode is U = k - b*w - L*c.
    rho = 1.5 * (o.lx - o.lz);
    L = i.lz / o.lz;
    k = i.lx - i.ly / 7 + L * (rho - o.lx + o.ly / 7);
    b = (i.ly - L * o.ly) / 9;
    assert(rho.h < 1 && b.l > 0 && rho.l > 0);
    for (auto mode : {in, out}) {
      assert(mode.r.h < 4 && mode.r.l > 2 && mode.a.h < 1 && mode.a.l > 0);
      assert(mode.u.l > 2.5 && mode.L.h < 16);
    }
    assert(out.a.h < .2);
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
  Func f = fun(x.mid(), p, outer);
  I r = p.r, A = outer ? p.a : -p.a, u = p.u;
  I z = ball((x - x.mid()).mag());
  I e = outer ? (x.h < 3 ? I(2) : I(16)) : I(1);
  I B = meet(f.B + z * r, I(0, 1));
  if (z.h < .1)
    B = meet(B, f.B * I(.5, 2));
  B = meet(B, f.B - z * r * B);
  I C = meet(f.C + z * e * (u + (outer ? A : -A)), ball(e.h));
  I S = meet(f.S + z * e * (1 + (outer ? A : -A) / u), ball((e / u).h));
  for (int i = 0; i < 2; i++) {
    C = meet(C, f.C + z * (A * C - u * u * S));
    S = meet(S, f.S + z * (C + A * S));
  }
  I B1 = f.B1 + z * r * r / 2, C1 = f.C1 + z * e * p.L / 2, S1 = f.S1 + z * e * p.L / (2 * u);
  if (x.l > 0) {
    B1 = meet(B1, (B - 1) / x);
    C1 = meet(C1, (C - 1) / x);
    S1 = meet(S1, S / x);
  }
  return {B, C, S, B1, C1, S1};
}
// Input section (w,c), inner duration s, sign sg, outward (v,d),
// outer duration t, next inward (W,P), and a lower bound ne on extrema.
struct Data {
  I s, c, t, w, v, d, W, P;
  double gain = 0;
  int sg, ne;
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
  Cover(I beta) : p(beta) {
    for (int i = 0; i < 89; i++) {
      F.push_back(calc(i / 8., p.in, false));
      G.push_back(calc(i / 8., p.out, true));
    }
  }
  // Zero means no usable bound. Otherwise the cone is preserved and
  // the absolute first component grows by at least the returned factor.
  double cone(const Data &q) {
    if (q.W.l <= 0 || q.s.h > 3 || q.t.h > 5)
      return 0;
    auto i = p.in, o = p.out;
    auto f = tab(q.s, i, false), g = tab(q.t, o, true);
    I sig = q.sg;
    auto derivative = [&](I dw, I dc) {
      I u = -p.b * dw - p.L * dc;
      I delta = u / f.B;
      I X = delta - u * f.C + (-dw - (i.r + i.a) * u) * f.S;
      I V = i.r * delta + i.L * f.S * u + (f.C - i.a * f.S) * (-dw - i.r * u);
      // Express the variation in the signed exterior coordinates.
      I u1 = sig * (delta - (p.k - p.L * p.rho) * X - p.b * V) / p.L;
      I v = sig * (V - (o.h - i.h) * X);
      I M = sig * X - u1, N = v + o.r * u1;
      I Xf = u1 * g.B + M * g.C + (N - o.a * M) * g.S;
      I Vf = -o.r * u1 * g.B - o.L * g.S * M + (g.C + o.a * g.S) * N;
      I Y = -q.W / 9 - I(1) / 7, Z = (p.rho - q.P - o.lx - o.ly * Y) / o.lz;
      // Project along the field to the next inward section.
      I cw = -Vf - o.h * Xf - 9 * (1 - Y + Z) * Xf / q.W;
      I cc = -u1 * g.B - o.r * q.P * Xf / q.W;
      return std::pair<I, I>(cw, cc);
    };
    auto L = derivative(1, 0), R = derivative(0, 1);
    I slope(-.02, .02);
    I df = L.first + R.first * slope;
    I dg = L.second + R.second * slope;
    double gain = max(df.l, -df.h);
    if (gain <= 0 || dg.mag() > (gain * I(.02)).l)
      return 0;
    return gain;
  }
  bool inner(Data &q, int budget) {
    auto [s, c] = std::pair(q.s, q.c);
    assert(q.sg > 0 || s.l > 0);
    I sig = q.sg;
    auto [B, C, S, B1, C1, S1] = tab(s, p.in, false);
    auto [r, a, u, L, h, lx, ly, lz] = p.in;
    I b = p.b, k = p.k, m = p.L, cc = k - m * c;
    // D = (1-B(C+(a+r-1/b)S))/s
    I D = -B1 - B * (C1 + (a + r - 1 / b) * S1);
    if (s.l > 0)
      D = meet(D, (1 - B * (C + (a + r - 1 / b) * S)) / s);
    // Indeterminate division must retain the entire candidate.
    if (D.l <= 0) {
      q.w = q.v = I(0, 940);
      q.d = I(0, 2);
      q.ne = q.sg == 1 ? 1 : 0;
      return true;
    }

    I N = (q.sg < 0 ? I(2) / s : I(0)) - sig * (C1 + (a - cc / b) * S1);
    I Q = N / D;
    I U = sig * B * Q;
    I w = (cc - U) / b;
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
    I decay = tab(s, p.out, true).B;
    d = meet(d, decay * (q.sg > 0 ? c : 2 * p.rho - c) + 2 * p.rho * (1 - decay) * I(0, 1));
    d = meet(d, I(0, 2));
    v = meet(meet(v, (Q - k + m * d) / b), {0, 940});
    if (v.empty() || d.empty())
      return false;
    // Ignore uncertain signs. Count only forced alternations.
    int last = -1, ne = 0;
    for (int i = 1; i <= 8 * s.l; i++) {
      auto z = F[i];
      I x = U / z.B + (1 - U) * z.C + (a * (1 - U) - w - r * U) * z.S;
      if (!overlap(x, {-1, 1}))
        return false;
      I vel = r * U / z.B + (U - 1) * L * z.S + (z.C - a * z.S) * (-w - r * U);
      if (last == 1 ? vel.h < 0 : vel.l > 0) {
        last = -last;
        ne++;
      }
    }
    if (last != q.sg)
      ne++;
    if (ne + 1 > budget)
      return false;
    q.w = w;
    q.v = v;
    q.d = d;
    q.ne = ne;
    return true;
  }
  bool outer(Data &q, int budget) {
    I v = q.v, d = q.d, t = q.t;
    auto [r, a, u, L, h, lx, ly, lz] = p.out;
    auto [B, C, S, B1, C1, S1] = tab(t, p.out, true);
    I e = (r + a) * d - a / 2;
    // Residual divided by t, extended continuously to t=0.
    I dx = -d * B1 + (d - .5) * C1 + (v - e) * S1;
    if (!dx.zero())
      return false;
    if (!S1.zero()) {
      v = meet(v, e + (d * B1 - (d - .5) * C1) / S1);
      if (v.empty())
        return false;
    }
    I P = d * B;
    I W = -r * P + L * S * (d - .5) - (C + a * S) * (v - r * d);
    W = meet(W, {0, 940});
    if (W.empty())
      return false;
    int last = 1, ne = q.ne;
    for (int i = 1; i <= 8 * t.l; i++) {
      auto z = G[i];
      I x = 1.5 - d * z.B + (d - .5) * z.C + (v - e) * z.S;
      if (x.h < 1)
        return false;
      I vel = r * d * z.B - L * z.S * (d - .5) + (z.C + a * z.S) * (v - r * d);
      if (last == 1 ? vel.h < 0 : vel.l > 0) {
        last = -last;
        ne++;
      }
    }
    if (last == 1)
      ne++;
    if (ne > budget)
      return false;
    q.ne = ne;
    q.W = W;
    q.P = P;
    q.v = v;
    return true;
  }
};
using Cells = std::vector<Data>;
struct Task {
  Cover g;
  int n, ns[4], bud[4], count;
  Cells C[4], D[4];
  // Signed budgets use the exit sign for the inner part of each visit.
  Task(I beta, std::initializer_list<int> word) : g(beta), n(word.size()) {
    assert(1 <= n && n <= 4);
    int j = 0;
    for (int v : word) {
      ns[j] = v > 0 ? 1 : -1;
      bud[j++] = std::abs(v);
    }
    // Identical positions may share a list of candidate boxes.
    count = std::all_of(word.begin(), word.end(), [&](int v) { return v == *word.begin(); })
                ? 1
                : n;
  }
  void initial(int j) {
    int sg = ns[j], budget = bud[j];
    double cgrid[] = {0, .002, .01, .03, .06, .10, .15, .2, .3, .45, .65, 1, 1.5, 2};
    for (int i = 0; i < 176; i++)
      for (int k = 0; k < 13; k++) {
        Data q{};
        q.c = {cgrid[k], cgrid[k + 1]};
        q.sg = sg;
        q.s = {i / 16., (i + 1) / 16.};
        if (i == 0 && sg < 0)
          q.s.l = 1. / 512;
        if (!g.inner(q, budget))
          continue;
        for (int a = 0; a < 88; a++) {
          Data b = q;
          b.t = I(a / 8., (a + 1) / 8.);
          if (g.outer(b, budget))
            C[j].push_back(b);
        }
      }
  }
  static bool viable(const Data &x, const Data &y) {
    return overlap(x.P, y.c) && overlap(x.W, y.w);
  }
  void prune() {
    bool changed = true;
    // For longer words certify expansion only if every surviving
    // vertex expands. For n <= 2 use each individual closed walk.
    if (n > 2) {
      double gain = 10;
      for (int j = 0; j < count; j++)
        for (auto &x : C[j])
          gain = min(gain, x.gain);
      if (gain > 1) {
        for (int j = 0; j < count; j++)
          C[j].clear();
        return;
      }
    }
    while (changed) {
      changed = false;
      for (int j = 0; j < count; j++) {
        int next = (j + 1) % count, prev = (j + count - 1) % count;
        D[j].clear();
        for (auto &x : C[j]) {
          if (n == 1 && x.gain > 1)
            continue;
          if (n == 1) {
            if (!viable(x, x) || x.s.h + x.t.h < .13)
              continue;
          } else {
            bool out = false, in = false;
            for (auto &y : C[next])
              if (viable(x, y) && (n != 2 || (viable(y, x) && (I(y.gain) * x.gain).l <= 1 &&
                                              x.s.h + x.t.h + y.s.h + y.t.h > .13))) {
                out = true;
                break;
              }
            if (!out)
              continue;
            if (n > 2) {
              for (auto &y : C[prev])
                if (viable(y, x)) {
                  in = true;
                  break;
                }
              if (!in)
                continue;
            }
          }
          D[j].push_back(x);
        }
        if (C[j].size() != D[j].size())
          changed = true;
        C[j].swap(D[j]);
      }
    }
  }
  void split(int j) {
    auto &c = C[j];
    auto &d = D[j];
    d.clear();
    for (auto &q : c) {
      for (int a = 0; a < 2; a++) {
        Data x = q;
        if ((q.sg < 0 && q.s.width() > .02 * q.s.l) ||
            (q.s.width() >= q.t.width() && q.s.width() >= q.c.width()))
          x.s = q.s.child(a);
        else if (q.t.width() >= q.c.width())
          x.t = q.t.child(a);
        else
          x.c = q.c.child(a);
        if (g.inner(x, bud[j]) && g.outer(x, bud[j])) {
          x.gain = g.cone(x);
          d.push_back(x);
        }
      }
    }
    c.swap(d);
  }

  bool run(int timecode, int kind) {
    size_t initial_cells = 0, cells = 0, peak = 0;
    for (int j = 0; j < count; j++) {
      initial(j);
      initial_cells += C[j].size();
    }
    prune();
    for (int i = 0; i < 45; i++) {
      size_t todo = 0;
      for (int j = 0; j < count; j++)
        todo += C[j].size();
      peak = max(peak, todo);
      if (C[0].empty()) {
        printf("%d,%d,0,%d,%zu,%zu,%zu\n", timecode, kind, i, initial_cells, peak, cells);
        fflush(stdout);
        return true;
      }
      if (todo > 30000)
        break;
      cells += todo;
      for (int j = 0; j < count; j++)
        split(j);
      prune();
    }
    printf("%d,%d,1,-1,%zu,%zu,%zu\n", timecode, kind, initial_cells, peak, cells);
    fflush(stdout);
    return false;
  }
};
int main(int argc, char **argv) {
  static_assert(std::numeric_limits<double>::is_iec559 && DBL_MANT_DIG == 53 &&
                FLT_EVAL_METHOD == 0);
  assert(std::fegetround() == FE_TONEAREST);
  int lo = 0, hi = 70;
  if (argc > 1) {
    auto end = argv[1] + std::strlen(argv[1]);
    auto result = std::from_chars(argv[1], end, lo);
    if (argc != 2 || result.ec != std::errc{} || result.ptr != end || lo < 0 || lo >= 70) {
      std::fprintf(stderr, "Usage: census [index 0..69]\n");
      return 2;
    }
    hi = lo + 1;
  }
  std::puts("beta_index,case,unresolved,depth,initial_cells,peak_surviving,split_cells");
  int failed = 0;
  for (int j = lo; j < hi; ++j) {
    I beta = 14 + I(j, j + 1) / 100;
    failed += !Task(beta, {+4}).run(j, 1);
    failed += !Task(beta, {+2, +2}).run(j, 2);
    failed += !Task(beta, {-3, -1}).run(j, 3);
    failed += !Task(beta, {+2, -1, -1}).run(j, 4);
    failed += !Task(beta, {-1, -1, -1, -1}).run(j, 5);
  }
  return failed ? 1 : 0;
}

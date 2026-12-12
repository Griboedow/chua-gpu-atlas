// Exclusion of low equilibrium crossing counts throughout the atlas box.
// See results/chua-stopping/README.md for the argument and replay.
#define CHUA_ROTATION_LIBRARY
#include "../chua_rotation/rotation.cpp"
#include <charconv>
#include <cstring>

struct Cell : Data {
  I a, b, g, h, denominator, divergence, Q;
};
using Cells = std::vector<Cell>;
struct Low : Cover {
  std::map<std::pair<double, double>, Func> long_grid;
  std::vector<Func> sample;
  Low(I beta, I alpha, I h0, I h1) : Cover(beta, alpha, h0, h1) {
    for (int i = 0; i <= 84; i++)
      sample.push_back(long_fun(i / 8.));
  }
  // Use calc inside its proven range. Double the time outside it.
  Func long_fun(I t) {
    if (t.h <= 2.75)
      return tab(t, p.out, true);
    auto [it, fresh] = long_grid.try_emplace(std::pair(t.l, t.h));
    if (fresh) {
      auto f = long_fun({t.l * .5, t.h * .5});
      I B = f.B * f.B, C = f.C * f.C - p.out.u * p.out.u * f.S * f.S, S = 2 * f.C * f.S;
      it->second = {B, C, S, (B - 1) / t, (C - 1) / t, S / t};
    }
    return it->second;
  }
  // Jacobian on the inward section scaled by W exp(-rs).
  void jac(Cell &q) {
    auto i = p.in, o = p.out;
    auto f = tab(q.s, i, false), g = long_fun(q.t);
    if (q.s.l >= 7) {
      f.B = I(0, 1e-6);
      f.C = ball(.003);
      f.S = ball(.0012);
    }
    auto col = [&](I dw, I dc) {
      I sig = q.sg, U = -p.b * dw - p.L * dc, A = -dw - i.r * U;
      I G = f.B * (-U * f.C + (A - i.a * U) * f.S);
      I J = f.B * (i.L * f.S * U + (f.C - i.a * f.S) * A);
      I D = i.r - o.r + 1 + i.h;
      I m = p.rho * o.r / (i.r + o.r);
      I H = o.h - i.h;
      I u = sig * (m * U - (D * G + J) / p.m0);
      I M = sig * ((1 - m) * U + (1 + D / p.m0) * G + J / p.m0);
      I N = sig * ((i.r - H + o.r * m) * U + (1 - o.r / p.m0) * J - (H + o.r * D / p.m0) * G);
      I x = u * g.B + M * g.C + (N - o.a * M) * g.S;
      I v = -o.r * u * g.B - o.L * g.S * M + (g.C + o.a * g.S) * N;
      I acc = -o.r * o.r * q.P - o.L * (q.P - p.half) - 2 * o.a * (q.W + o.r * q.P);
      return std::pair<I, I>(-v * q.W - acc * x, -u * g.B * q.W - o.r * q.P * x);
    };
    auto a = col(1, 0), b = col(0, 1);
    q.a = a.first;
    q.b = b.first;
    q.g = a.second;
    q.h = b.second;
    q.denominator = f.B * q.W;
    q.divergence = q.s.l >= 7 ? I(-1000, 1000) : (-1 - p.h0) * q.s - (1 + p.h1) * q.t;
  }
  // Cell::Q stores Q/b from the crossing theorem.
  bool start(Cell &q) {
    if (!inner(q))
      return false;
    q.w = meet(q.w, I(0, speed) - kappa * q.c);
    if (q.w.empty())
      return false;
    auto i = p.in;
    q.Q = q.v + p.k0 - p.m0 * q.d;
    auto f = tab(q.s, i, false);
    if (q.s.l >= 7) {
      f.B = I(0, 1e-6);
      f.C = ball(.003);
      f.S = ball(.0012);
    }
    I den = 1 - f.B * (f.C + (i.a + i.r - 1 / p.b) * f.S);
    if (den.l > 0)
      q.Q = meet(q.Q, (1 - q.sg * (f.C + (i.a - p.k0 + p.m0 * q.c) * f.S)) / (den * p.b));
    return !q.Q.empty();
  }
  bool finish(Cell &q, int budget) {
    I v = q.v, d = q.d, t = q.t, H = p.half;
    auto r = p.out.r, a = p.out.a, L = p.out.L;
    I Z = v - (r + a) * d + a * H;
    auto f = long_fun(t);
    I B = f.B, C = f.C, S = f.S;
    I U = q.Q - p.k0, M = p.m0 - r;
    // The endpoint equation is affine in d once Q/b is known.
    I D = C - B + (M - a) * S;
    I R = H * (1 - C + a * S) + U * S;
    if (!(R + D * d).zero())
      return false;
    if (!D.zero()) {
      d = q.d = meet(d, -R / D);
      if (d.empty())
        return false;
    }
    if (t.h <= 2.25) {
      if (!outer(q))
        return false;
      v = q.v;
    } else {
      I P = B * d;
      I dx = H - P + (d - H) * C + Z * S;
      if (!dx.zero())
        return false;
      if (!S.zero()) {
        v = meet(v, (r + a) * d - a * H + (P - H - (d - H) * C) / S);
        if (v.empty())
          return false;
      }
      q.W = meet(-r * P + L * S * (d - H) - (C + a * S) * (v - r * d), I(0, 940));
      q.P = P;
      q.v = v;
    }
    I V = meet(v - r * d, U + M * d);
    if (V.empty())
      return false;
    q.W = meet(q.W, -r * q.P + L * S * (d - H) - (C + a * S) * V);
    q.P = meet(q.P, I(0, 1. / 256));
    q.W = meet(q.W, I(0, speed) - kappa * q.P);
    if (q.P.empty() || q.W.empty())
      return false;
    I Z2 = V - a * (d - H);
    int count = 0;
    bool neg = true;
    for (int i = 1; i <= 8 * t.l; i++) {
      auto z = sample[i];
      I a0 = -d * z.B + (d - H) * z.C + Z2 * z.S;
      if ((H + a0).h < 0)
        return false;
      if (a0.h < 0)
        neg = true;
      if (a0.l > 0 && neg) {
        neg = false;
        if (++count > budget)
          return false;
      }
    }
    jac(q);
    return true;
  }
  static bool viable(const Cell &x, const Cell &y) {
    return overlap(x.P, y.c) && overlap(x.W, y.w);
  }
  static double bound(I z) {
    return z.h <= -5 ? 1.007 : z.h <= -3 ? 1.05 : z.h <= -2 ? 1.14 : z.h <= -1 ? 1.37 : 2;
  }
  static bool stable(const Cell &x, const Cell &y) {
    if (!viable(x, y) || !viable(y, x))
      return false;
    I tr = x.a * y.a + x.b * y.g + x.g * y.b + x.h * y.h;
    return overlap(tr,
                   ball((bound(x.divergence + y.divergence) * x.denominator * y.denominator).h));
  }
  bool single(Cell &x) {
    if (!viable(x, x))
      return false;
    I tr = x.a + x.h;
    return overlap(tr, ball((bound(x.divergence) * x.denominator).h));
  }
  // Only same-side exits remain by the mixed-sign theorem in visits.cpp.
  // Case 1 covers one visit with up to 4 passages. Case 2 covers two
  // visits with one each. The same theorem supplies c < 1/256.
  int run(int mode, Cells &cur) {
    int budget = mode == 1 ? 4 : 1;
    Cells next;
    if (!cur.empty()) {
      for (auto x : cur)
        if (start(x) && finish(x, budget))
          next.push_back(x);
      cur.swap(next);
    } else {
      // Last slab represents all s >= 7, using the rotation tail.
      for (int i = 0; i < 113; i++)
        for (int k = 0; k < 2; k++) {
          Cell q{};
          double cgrid[] = {0, 0.00005, 1. / 256};
          q.sg = 1;
          q.s = I(i / 16., (i + 1) / 16.);
          q.c = {cgrid[k], cgrid[k + 1]};
          if (!start(q))
            continue;
          for (int a = 0; a < (mode == 1 ? 84 : 34); a++) {
            Cell b = q;
            b.t = I(a / 8., (a + 1) / 8.);
            if (finish(b, budget))
              cur.push_back(b);
          }
        }
    }
    int total = 0;
    for (int stage = 0;; stage++) {
      next.clear();
      // Intersecting speed intervals must share a bin, including endpoints.
      std::vector<const Cell *> bins[40];
      if (mode != 1)
        for (auto &y : cur) {
          assert(y.w.l >= 0 && y.w.h < 2.5 && y.W.l >= 0 && y.W.h < 2.5);
          for (int k = int(y.w.l * 16); k <= int(y.w.h * 16); k++)
            bins[k].push_back(&y);
        }
      for (auto &x : cur) {
        if (mode == 1) {
          if (single(x))
            next.push_back(x);
        } else {
          bool good = false;
          for (int k = int(x.W.l * 16); k <= int(x.W.h * 16) && !good; k++)
            for (auto y : bins[k])
              if (stable(x, *y)) {
                good = true;
                break;
              }
          if (good)
            next.push_back(x);
        }
      }
      cur.swap(next);

      total += cur.size();
      if (cur.empty())
        return total;
      if (cur.size() > 1250 || stage >= 25)
        return -total;
      next.clear();
      for (auto &q : cur)
        for (int j = 0; j < 2; j++) {
          Cell x = q;
          double ds = q.s.l >= 7 ? 0 : q.s.width(), dt = q.t.width(), dc = q.c.width();
          if (ds >= dt && ds >= dc)
            x.s = q.s.child(j);
          else if (dt >= dc)
            x.t = q.t.child(j);
          else
            x.c = q.c.child(j);
          if (start(x) && finish(x, budget))
            next.push_back(x);
        }
      cur.swap(next);
    }
  }
};
struct Summary {
  int children = 0, deepest = 0, failed = 0;
  long long cells = 0;
  void visit(const Domain &z, int mode, Cells cur, int depth = 0) {
    Low g(z[0], z[1], z[2], z[3]);
    children++;
    deepest = max(depth, deepest);
    int status = g.run(mode, cur);
    cells += std::abs(status);
    if (status >= 0)
      return;
    if (depth >= 12) {
      failed++;
      return;
    }
    int axis = std::array<int, 4>{2, 0, 3, 1}[depth % 4];
    for (int j = 0; j < 2; j++) {
      auto child = z;
      child[axis] = z[axis].child(j);
      visit(child, mode, cur, depth + 1);
    }
  }
};
int main(int argc, char **argv) {
  assert(std::fegetround() == FE_TONEAREST);
  constexpr int n = 28;
  int fail = 0, shard = -1;
  if (argc > 1) {
    const char *end = argv[1] + std::strlen(argv[1]);
    const auto arg = std::from_chars(argv[1], end, shard);
    if (argc != 2 || arg.ec != std::errc{} || arg.ptr != end || shard < 0 || shard >= n) {
      std::fprintf(stderr, "usage: small [beta_index_from_0_to_27]\n");
      return 2;
    }
  }
  for (int j = 0; j < n; j++) {
    if (shard >= 0 && shard != j)
      continue;
    Summary result[2];
    for (int k = 0; k < 5; k++)
      for (int l = 0; l < 3; l++)
        for (int a = 0; a < 2; a++) {
          Domain z = {14 + I(7) * I(j, j + 1) / (10 * n), 9 + I(15) * I(a, a + 1) / 2000,
                      -I(13) / 10 + I(3) * I(k, k + 1) / 500, I(257) / 100 + I(l, l + 1) / 300};
          for (int mode = 1; mode <= 2; mode++)
            result[mode - 1].visit(z, mode, {});
        }
    for (int mode = 1; mode <= 2; mode++) {
      auto s = result[mode - 1];
      printf("%d,%d,%d,%d,%lld,%d\n", j, mode, s.children, s.deepest, s.cells, s.failed);
      fail += s.failed;
      fflush(stdout);
    }
  }
  return fail ? 1 : 0;
}

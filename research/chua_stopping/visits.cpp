// Passage budgets per exterior visit throughout the atlas box.
// See results/chua-stopping/README.md for the argument and replay.
#define CHUA_ROTATION_LIBRARY
#include "../chua_rotation/rotation.cpp"

struct Visit : Cover {
  // Upper bounds for H² exp(-2 A [q + (k-7/4) p]).
  // Index 0 is k=6, index 1 k=5, both with q=0.
  // Indices 2 to 18 have k=6 and q=(index-1)/16.
  I limit[19];
  double step;
  long long tested = 0;
  std::vector<Data> unresolved;
  explicit Visit(const Domain &z, int depth) : Cover(z[0], z[1], z[2], z[3]) {
    step = 1. / (256 << std::min(depth / 2, 4));
    const auto &o = p.out;
    for (int i = 0; i < 19; i++) {
      I exponent = (i == 1 ? 13 : 17) * (I(314159) / 100000) * o.a / o.u;
      if (i >= 2)
        exponent = exponent + 2 * o.a * (i - 1) / 16;
      I factor = 1;
      for (int k = 20; k >= 1; k--)
        factor = 1 + factor * exponent / k;
      limit[i] = p.half * p.half / factor;
    }
  }
  static constexpr double cmax = 1. / 256;
  // Reject a possible return with P >= cmax using the original input cap.
  bool low(Data q, I t, int left) {
    if ((q.d * tab(t, p.out, true).B).h < cmax)
      return true;
    q.t = t;
    if (!outer(q) || q.P.h < cmax || (q.W + kappa * q.P).l > speed)
      return true;
    return left > 0 && low(q, t.child(0), left - 1) && low(q, t.child(1), left - 1);
  }
  // A change of side must consume a faster input and produce a slower output.
  static constexpr double split = 127. / 64;
  bool slow(Data q, I t, int left) {
    q.t = t;
    if (!outer(q) || q.P.l >= cmax || q.W.h < split)
      return true;
    return left > 0 && slow(q, t.child(0), left - 1) && slow(q, t.child(1), left - 1);
  }
  bool excluded(Data &q) {
    tested++;
    if (!inner(q))
      return true;
    if ((q.w + kappa * q.c).l > speed)
      return true;
    // For t >= 13/8 the bound P <= 2 exp(-3.9 t) already suffices.
    for (int j = 0; j < 13; j++)
      if (!low(q, I(j / 8., (j + 1) / 8.), 5))
        return false;
    // The following tests need only cover inputs below cmax.
    if (q.c.l >= cmax)
      return true;
    // Longer visits contain a negative cosine crest. The analytic bound applies.
    if (q.sg < 0) {
      if (q.w.l <= split)
        return false;
      for (int j = 0; j < 18; j++)
        if (!slow(q, I(j / 8., (j + 1) / 8.), 5))
          return false;
    }
    auto i = p.in, o = p.out;
    I Q = q.v + p.k0 - p.m0 * q.d;
    auto f = tab(q.s, i, false);
    if (q.s.l >= 7) {
      f.B = I(0, 1e-6);
      f.C = ball(.003);
      f.S = ball(.0012);
    }
    I den = 1 - f.B * (f.C + (i.a + i.r - 1 / p.b) * f.S);
    if (den.l > 0)
      Q = meet(Q, (1 - q.sg * (f.C + (i.a - p.k0 + p.m0 * q.c) * f.S)) / (den * p.b));
    if (Q.empty())
      return true;
    I M = q.d - p.half;
    I V = meet(q.v - o.r * q.d, Q - p.k0 + (p.m0 - o.r) * q.d);
    if (V.empty())
      return true;
    I Z = V - o.a * M;
    auto sq = [](I y) { return y.zero() ? 0. : (y * y).l; };
    double lower = (sq(M) + I(sq(Z / o.u))).l;
    if (lower > limit[q.sg > 0].h)
      return true;
    if (q.sg > 0 || lower <= limit[18].h)
      return false;
    // Sharpen the earliest possible positive excursion, if necessary.
    for (int j = 0; j < 34; j++) {
      auto t = tab(I(j / 32., (j + 1) / 32.), o, true);
      if ((-q.d * t.B + M * t.C + Z * t.S).h >= 0)
        return false;
      if (j % 2 == 1 && lower > limit[2 + j / 2].h)
        return true;
    }
    return false;
  }
  void attempt(Data q) {
    if (excluded(q))
      return;
    double ds = q.s.l >= 7 ? 0 : q.s.width(), dc = q.c.width();
    if (ds <= step && dc <= 2 * step) {
      unresolved.push_back(q);
      return;
    }
    for (int i = 0; i < 2; i++) {
      Data x = q;
      if (ds > .5 * dc)
        x.s = q.s.child(i);
      else
        x.c = q.c.child(i);
      attempt(x);
    }
  }
  void check(const std::vector<Data> &items) {
    if (!items.empty()) {
      for (auto x : items)
        attempt(x);
    } else {
      for (int sg : {1, -1})
        for (int i = 0; i < 113; i++) {
          Data x{};
          x.s = {i / 16., (i + 1) / 16.};
          x.c = {0, cap};
          x.sg = sg;
          if (!i && sg < 0)
            x.s.l = 1. / 512;
          attempt(x);
        }
    }
  }
};
struct Report {
  int children = 0, deepest = 0, failed = 0;
  long long cells = 0;
  void visit(const Domain &z, const std::vector<Data> &candidates, int depth = 0) {
    Visit g(z, depth);
    children++;
    deepest = max(depth, deepest);
    g.check(candidates);
    cells += g.tested;
    if (g.unresolved.empty())
      return;
    if (depth >= 10) {
      auto x = g.unresolved.front();
      if (failed < 3)
        fprintf(stderr, "ambiguous sg %d s=%g-%g c=%g-%g d=%g-%g v=%g-%g count=%zu\n", x.sg, x.s.l,
                x.s.h, x.c.l, x.c.h, x.d.l, x.d.h, x.v.l, x.v.h, g.unresolved.size());
      failed++;
      return;
    }
    int axis = std::array<int, 4>{2, 0, 3, 1}[depth % 4];
    for (int j = 0; j < 2; j++) {
      auto child = z;
      child[axis] = z[axis].child(j);
      visit(child, g.unresolved, depth + 1);
    }
  }
};
int main() {
  assert(std::fegetround() == FE_TONEAREST);
  int n = 28, fail = 0;
  for (int j = 0; j < n; j++) {
    Report result;
    for (int k = 0; k < 5; k++)
      for (int l = 0; l < 3; l++)
        for (int a = 0; a < 2; a++) {
          Domain z = {14 + I(7) * I(j, j + 1) / (10 * n), 9 + I(15) * I(a, a + 1) / 2000,
                      -I(13) / 10 + I(3) * I(k, k + 1) / 500, I(257) / 100 + I(l, l + 1) / 300};
          result.visit(z, {});
        }
    const auto &s = result;
    printf("%d,%d,%d,%lld,%d\n", j, s.children, s.deepest, s.cells, s.failed);
    fail += s.failed;
    fflush(stdout);
  }
  return fail ? 1 : 0;
}

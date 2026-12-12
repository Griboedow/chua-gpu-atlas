// Bounds on exterior flights, conditional on the three exclusions in rotation.cpp.
// See results/chua-rotation/LINK.md for the statement and replay.
#define CHUA_ROTATION_LIBRARY
#include "rotation.cpp"

struct LinkCover : Cover {
  using Cover::Cover;
  bool prove(Data q) {
    if (!inner(q))
      return true;
    if ((q.w + kappa * q.c).l > speed)
      return true;
    // The row nu gives xfactor*x + b*velocity + a constant minus zfactor times the deficit.
    auto r = p.out;
    if (q.v.h >= 3.875 || q.d.h >= (I(13) / 20).l)
      return false;
    I zfactor = I(53) / 100 / r.lz;
    I b = (I(143) / 200 - zfactor * r.ly) / p.alpha;
    I xfactor = 1 - zfactor * r.lx + b * p.h1;
    assert(xfactor.l > 0);
    I lower = xfactor + zfactor * p.rho - b * (p.h1 - p.h0);
    assert(b.l > 0);
    // Late in the flight, a nonnegative velocity suffices.
    if ((lower - zfactor / 10).l <= 0)
      return false;
    // Early in the flight, directly enclose velocity on sixteen closed intervals.
    for (int j = 0; j < 16; j++) {
      auto t = I(j / 32., (j + 1) / 32.);
      auto f = tab(t, r, true);
      I vel = r.r * q.d * f.B - r.L * (q.d - p.half) * f.S + (f.C + r.a * f.S) * (q.v - r.r * q.d);
      I nu = lower + b * vel - zfactor * q.d * f.B;
      if (nu.l <= 0)
        return false;
    }
    return true;
  }
  void recurse(Data q, int depth = 0) {
    calls++;
    if (prove(q))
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
    recurse(x, depth + 1);
    recurse(y, depth + 1);
  }
};
void link_check(const Domain &z, const std::vector<Data> &items, int depth = 0) {
  boxes++;
  md = max(md, depth);
  LinkCover g(14 + I(7) * z[0] / 10., 9 + I(15) * z[1] / 1000., -I(13) / 10 + I(3) * z[2] / 100.,
              I(257) / 100 + I(1) * z[3] / 100.);
  g.maxdepth = depth == 0 ? 5 : 1;
  for (auto i : items)
    g.recurse(i);
  tcalls += g.calls;
  if (g.remaining.empty())
    return;
  if (depth >= 16) {
    Data q = g.remaining.front(), r = q;
    g.inner(r);
    printf("unresolved sign %d s %.9g %.9g c %.9g %.9g w %.8g %.8g v %.8g %.8g d %.8g %.8g\n", q.sg,
           q.s.l, q.s.h, q.c.l, q.c.h, r.w.l, r.w.h, r.v.l, r.v.h, r.d.l, r.d.h);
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
    link_check(a, g.remaining, depth + 1);
  }
}
int main() {
  assert(std::fegetround() == FE_TONEAREST);
  puts("parameter_boxes,section_boxes,max_parameter_depth");
  std::vector<Data> inputs;
  for (int sig : {1, -1}) {
    for (int j = 0; j <= 56; j++) {
      Data q{};
      q.sg = sig;
      q.s = I(j == 0 && sig < 0 ? 1. / 512 : j / 8., (j + 1) / 8.);
      q.c = I(0, Cover::cap);
      inputs.push_back(q);
    }
  }
  for (int i = 0; i < 8; i++) {
    link_check(Domain{I(i, i + 1) / 8, I(0, 1), I(0, 1), I(0, 1)}, inputs);
  }
  printf("%ld,%ld,%d\n", boxes, tcalls, md);
}

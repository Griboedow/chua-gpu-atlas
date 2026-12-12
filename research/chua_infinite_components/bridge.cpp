// Interval proof of the swept surface used in WORD.md.
#define CHUA_ROTATION_LIBRARY
#include "../chua_rotation/rotation.cpp"

I exp0(I t) {
  // Taylor through degree 14, |x| <= 1/8, then repeated squaring.
  int n = 0;
  while (t.mag() > .125) {
    t = {t.l * .5, t.h * .5};
    ++n;
  }
  I y = 1;
  for (int j = 14; j >= 1; --j)
    y = 1 + t * y / j;
  y = y + ball(1e-20);
  while (n--)
    y = y * y;
  return y;
}
struct trig {
  I c, s;
};
trig angle(I t) {
  Real m{};
  m.u = 1;
  double a = t.mid();
  auto z = fun(a, m, true);
  I err = t - a;
  I rem = ball((err * err / 2).mag());
  return {z.C - z.S * err + rem, z.S + z.C * err + rem};
}
struct co {
  I U, V, G;
  I at(co t) { return U * t.U + V * t.V + G * t.G; }
};
thread_local long tests = 0, boxes_done = 0;
struct Trial {
  Physics p;
  I R, A, O, H, L, r, a, u, rho, Y, Z, D;
  std::vector<co> inner, outer;
  I T = I(11) / 25;
  Trial(const Domain &z)
      : p(14 + I(7) * z[0] / 10, 9 + I(15) * z[1] / 1000, -I(13) / 10 + I(3) * z[2] / 100,
          I(257) / 100 + I(1) * z[3] / 100) {
    R = p.out.r;
    A = p.out.a;
    O = p.out.u;
    H = p.half;
    L = (R + A) * (R + A) + O * O;
    r = p.in.r;
    a = p.in.a;
    u = p.in.u;
    rho = p.rho;
    Y = I(143) / 200;
    Z = I(53) / 100;
    D = I(651) / 1000;
    for (int i = 0; i < 215; ++i) {
      I t = I(i, i + 1) / 128;
      auto [c, s] = angle(u * t);
      I E = exp0(a * t);
      inner.push_back({exp0(-r * t), E * c, E * s});
    }
    for (int i = 0; i < 35; ++i) {
      I t = I(i, i + 1) / 64;
      auto [c, s] = angle(O * t);
      I E = exp0(A * t);
      outer.push_back({exp0(-R * t), E * c, E * s});
    }
  }
  I g(I t) {
    auto [c, s] = angle(O * t);
    return 1 - exp0(-(R + A) * t) * (c + (R + A) * s / O);
  }
  bool seed(I d, I v) {
    ++tests;
    if (v.l <= 0)
      return false;
    // Right exterior up to the cap, x>=1, xdot>=0 by construction.
    I n1 = 1 - Z * p.out.lx / p.out.lz, n2 = (Y + Z * R) / p.alpha, n3 = Z / p.out.lz;
    I base = n1 - n2 * p.h1 * H + n3 * rho;
    if (n1.l + (n2 * p.h1).l <= 0 || (base - n3 * d * exp0(-R / 2)).l <= 0)
      return false;
    for (auto time : outer) {
      I m = d - H, N = v - R * d;
      I speed = R * d * time.U - p.out.L * m * time.G / O + (time.V + A * time.G / O) * N;
      speed.l = max(speed.l, 0.);
      speed.h = max(speed.h, 0.);
      I x = H - d * time.U + m * time.V + (N - A * m) * time.G / O;
      x.l = max(x.l, 0.);
      x.h = max(x.h, 0.);
      if ((base - n3 * d * time.U + n2 * speed + (n1 + n2 * p.h1) * x).l <= 0)
        return false;
    }
    I U = p.k + p.b * v - p.L * d, V = 1 - U, G = (-v + r * U - a * V) / u;
    co x{U, V, G}, dx{-r * U, a * V + u * G, a * G - u * V};
    I h = p.h0, alpha = p.alpha, k0 = 1 - Z + (Y + Z) * h / alpha, k1 = -(Y + Z + Z * h) / alpha,
      k2 = Z / alpha;
    I j = k0 + k1 * a + k2 * (a * a - u * u), l = u * (k1 + 2 * a * k2);
    co nu{U * (k0 - k1 * r + k2 * r * r), j * V + l * G, j * G - l * V};
    I m = rho * R / ((R - a) * (R - a) + u * u);
    co proj{rho * R * U / (R + r), m * ((R - a) * V + u * G), m * ((R - a) * G - u * V)};
    for (auto time : inner) {
      auto X = x.at(time), N = nu.at(time), e = proj.at(time);
      if (N.l <= 0 || (X.h >= 1 && dx.at(time).h >= 0) || (X.l <= -1 && (e + rho).l <= .0625)) {
        return false;
      }
      if (e.l > rho.h)
        return true;
    }
    return false;
  }
  // mode 0,1,2 correspond to table pieces 1,2,3. Mode 3 covers all t >= 2.
  bool arc(I q, int mode, int n) {
    if (mode < 2 && q.width() > .08)
      return arc(q.child(0), mode, n - 1) && arc(q.child(1), mode, n - 1);
    I t, d, v;
    if (mode == 0) {
      t = q;
      auto [c, s] = angle(O * t);
      I B = R + A, f = exp0(-B * t);
      d = H / (1 - f * (c + B * s / O));
      if (d.l > D.h)
        return true;
      d = meet(d, I(0, D.h));
      v = R * H + d * f * L * s / O;
    } else if (mode == 1 || mode == 2) {
      t = mode == 1 ? q : I(2) / 25;
      d = mode == 1 ? D : D * q;
      auto [c, s] = angle(O * t);
      if ((H - d * g(t)).h < 0)
        return true;
      I w = (H - d * g(t)) * exp0(A * t) * O / s;
      v = R * d + d * exp0(-(R + A) * t) * (-R * c + (A * (A + R) + O * O) * s / O) +
          w * exp0(-A * t) * (c - A * s / O);
    } else {
      d = H / (1 + ball(.002));
      v = R * H + ball(.004);
    }
    if (seed(d, v))
      return true;
    if (n <= 0 || mode == 3) {
      if (debug)
        printf("failed %d t %.7f d %.6f %.6f v %.6f %.6f\n", mode, q.l, d.l, d.h, v.l, v.h);
      return false;
    }
    return arc(q.child(0), mode, n - 1) && arc(q.child(1), mode, n - 1);
  }
  bool debug = false;
  bool run() {
    if ((D * g(T) - H).h >= 0 || (D * g(I(47) / 100) - H).l <= 0)
      return false;
    return arc(I(0), 3, 0) && arc(I(.43999, 2), 0, 15) && arc(I(.079999, .470001), 1, 14) &&
           arc(I(0, 1), 2, 10);
  }
};
thread_local long depthmax = 0;
void verify(Domain z, int depth = 0) {
  Trial tr(z);
  if (tr.run()) {
    ++boxes_done;
    depthmax = max(depthmax, long(depth));
    return;
  }
  if (depth >= 24) {
    tr.debug = true;
    tr.run();
    for (auto t : z)
      printf(" %.5f", t.l);
    puts("");
    exit(1);
  }
  int j = 0;
  double score = 0;
  for (int i = 0; i < 4; i++) {
    double w = z[i].width() * std::array<double, 4>{25, 1, 6, 2}[i];
    if (w > score) {
      j = i;
      score = w;
    }
  }
  for (int i = 0; i < 2; ++i) {
    auto y = z;
    y[j] = z[j].child(i);
    verify(y, depth + 1);
  }
}
int main() {
  assert(std::fegetround() == FE_TONEAREST);
  long calls = 0, total = 0, depth = 0;
#pragma omp parallel for reduction(+ : calls, total) reduction(max : depth) schedule(dynamic)
  for (int j = 0; j < 32; ++j) {
    tests = boxes_done = depthmax = 0;
    int i = (j % 2) ? 31 - j / 2 : j / 2;
    verify({I(i, i + 1) / 32, I(0, 1), I(0, 1), I(0, 1)});
    calls += tests;
    total += boxes_done;
    depth = max(depth, depthmax);
  }
  printf("boxes,calls,maxdepth\n%ld,%ld,%ld\n", total, calls, depth);
}

// Enclose B^{-1}f over one cell. The polynomial on the right may have a
// remainder, for instance when differentiating the bordered linear system.
VP solve_linear(System &s, double &q, const VP &f = {}) {
  int m = s.m;
  V C = inverse(s), E = err(C, s);
  VP x(m), b(m);
  if (f.empty()) {
    // Last column of C, taken exactly as stored.
    for (int i = 0; i < m; i++)
      b[i] = C[i * m + m - 1];
  } else
    b = mul(C, f);
  for (int step = 0; step <= D; step++) {
    VP u(m);
    for (int j = 0; j < m; j++)
      for (int i : s.nz[j])
        u[i] = u[i] + s.A[i * m + j] * x[j];
    auto y = mul(C, u);
    if (step == D) {
      for (int i = 0; i < m; i++)
        u[i] = b[i] - y[i];
      V z = bound(u), r = radius(E, z, 1e8);
      q = max(q, ratio(E, z, r));
      for (int i = 0; i < m; i++)
        x[i].r = r[i];
      return x;
    }
    for (int i = 0; i < m; i++)
      for (int j = 0; j < K; j++)
        if (degree[j] == step)
          x[i].c[j] += b[i].c[j] - y[i].c[j];
  }
  throw runtime_error("unreachable");
}

// Right side of B_m Y = -B'_m W at W_beta = 0. The columns multiplying
// state and duration variations suffice at every such zero.
VP change(const Controls &P, const VP &X, const VP &V, const VP &W, int mark) {
  const C a = P[0], h = P[1], g = P[2], B = X.back();
  const int n = X.size() - 1;
  VP f(n + 1);
  for (int out = 0; out < 2; out++) {
    C H = out ? g : h;
    C c0 = out ? 1. - h / g : 0;
    Mode modes[2] = {root(a, H, B, out, false), root(a, H, B, out, true)};
    for (int l = out ? 0 : 3; l < n; l += 6) {
      int j = (l + 3) % n;
      auto side = [](int u) { return u / 12 % 2 ? -1. : 1.; };
      C c = c0 * side(l), t = X[l + 2];
      for (int ix = 0; ix < 2; ix++) {
        auto [r, L, q, db, dq, d] = modes[ix];
        int u = d > 0 ? l : j, v = d > 0 ? j : l;
        double su = (u == 0 && j == 0) ? seam(n) : 1, sv = (v == 0 && j == 0) ? seam(n) : 1;
        double mu = u == 0 && j == 0 ? su * mark : 1, mv = v == 0 && j == 0 ? sv * mark : 1;
        C R = d * r, dR = d * db * C(V.back());
        C E = exp_model(R * t), delta = R * C(V[l + 2]) + dR * t;
        C X0 = su * (side(u) + L * C(X[u]) + q * C(X[u + 1])) + c * (q - 1.);
        C dX0 = su * (L * C(V[u]) + q * C(V[u + 1])) +
                (su * (db * C(X[u]) + dq * C(X[u + 1])) + c * dq) * C(V.back());
        C val = mu * (L * C(W[u]) + q * C(W[u + 1])) + R * X0 * C(W[l + 2]);
        C deriv = mu * (db * C(W[u]) + dq * C(W[u + 1])) * C(V.back()) +
                  (dR * X0 + R * dX0) * C(W[l + 2]);
        C z =
            mv * (db * C(W[v]) + dq * C(W[v + 1])) * C(V.back()) - E * (delta * val + deriv);
        f[l + ix] = z.x;
        if (ix)
          f[l + 2] = z.y;
      }
    }
  }
  return f;
}
int sign_of(const Poly &v) {
  double t = v.tail();
  return v.c[0] > t ? 1 : v.c[0] < -t ? -1 : 0;
}
// The signed return determinant has modulus below one on the chart.
// Test simple crossings only in cells that cannot exclude a neutral point.
struct Width {
  int signs[2] = {0, 0};
  unsigned long long hits[2] = {0, 0};
  double maxv = 0;
  void audit(System &s, const Controls &P, const VP &guess, const V &d) {
    VP X = guess;
    for (int j = 0; j < s.m; j++)
      X[j].r = d[j];
    // Re-evaluate the matrix on the inner solution enclosure.
    s.eval(P, X);
    Poly div;
    for (int l = 0; l < s.m - 1; l += 3)
      div = div - (P[l % 6 == 0 ? 2 : 1] + 1) * X[l + 2];
    assert(sign_of(div) < 0);
    double q = 0;
    VP V = solve_linear(s, q);
    maxv = max(maxv, V.back().top());
    for (int i = 0; i < 2; i++) {
      int mark = i ? -1 : 1;
      if (i)
        s.flip();
      VP W = i ? solve_linear(s, q) : V;
      if (sign_of(W.back()))
        continue;
      auto Y = solve_linear(s, q, change(P, X, V, W, mark));
      Poly y = Y.back();
      int t = sign_of(y);
      if (t == 0 || (signs[i] && t != signs[i])) {
        cerr << "mark " << mark << " speed " << y.c[0] << " +/- " << y.tail()
             << " (remainder " << y.r << ")" << endl;
        throw runtime_error("crossing slope");
      }
      signs[i] = t;
      hits[i]++;
    }
    assert(q < 1.);
  }
};

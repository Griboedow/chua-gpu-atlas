// Parameter-dependent interval contractions for repeated symmetric charts.
#include <algorithm>
#include <array>
#include <cassert>
#include <cfenv>
#include <cfloat>
#include <cmath>
#include <complex>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>
#ifdef __FAST_MATH__
#error build without -ffast-math
#endif
#ifdef NDEBUG
#error assertions must be enabled
#endif
using namespace std;
using Z = complex<double>;
using V = vector<double>;
// Four normalized variables and all monomials through total degree three.
// Each scalar encloses its polynomial plus a uniform absolute error.
// See results/chua-symmetric/INTERVAL.md for the rounding and truncation bounds.
constexpr int K = 35, D = 4;
constexpr double eps = 0x1p-42, tiny = 1e-250;
constexpr double cap = 1e15;
inline double pad(double x) {
  assert(x >= 0 && x < cap);
  return x * (1 + eps) + tiny;
}
struct Term {
  int i, j, k;
};
int degree[K];
vector<Term> terms;
void init() {
  vector<vector<int>> idx = {{}};
  for (int l = 1; l < D; l++) {
    int m = idx.size();
    for (int i = 0; i < m; i++)
      if (idx[i].size() == unsigned(l - 1)) {
        for (int j = idx[i].empty() ? 0 : idx[i].back(); j < 4; j++) {
          auto y = idx[i];
          y.push_back(j);
          idx.push_back(y);
        }
      }
  }
  assert(idx.size() == K);
  for (int i = 0; i < K; i++) {
    degree[i] = idx[i].size();
    for (int j = 0; j < K; j++)
      if (idx[i].size() + idx[j].size() < D) {
        auto y = idx[i];
        y.insert(y.end(), idx[j].begin(), idx[j].end());
        sort(y.begin(), y.end());
        int k = find(idx.begin(), idx.end(), y) - idx.begin();
        assert(k < K);
        terms.push_back({i, j, k});
      }
  }
}
struct Poly {
  double c[K], r;
  Poly(double a = 0, double b = 0) : c{}, r(b) { c[0] = a; }
  double norm(int i = 0) const {
    double s = 0;
    for (; i < K; i++)
      s += abs(c[i]);
    assert(s < cap);
    return s;
  }
  double top() const { return pad(norm() + r); }
  double tail() const { return pad(norm(1) + r); }
  Poly operator-() const {
    Poly u = *this;
    for (double &a : u.c)
      a = -a;
    return u;
  }
  friend Poly operator+(const Poly &a, const Poly &b) {
    Poly u;
    for (int i = 0; i < K; i++)
      u.c[i] = a.c[i] + b.c[i];
    u.r = pad(a.r + b.r + eps * u.norm());
    return u;
  }
  friend Poly operator-(const Poly &a, const Poly &b) { return a + (-b); }
  friend Poly operator*(const Poly &a, double b) {
    Poly u;
    assert(abs(b) < cap);
    for (int i = 0; i < K; i++)
      u.c[i] = a.c[i] * b;
    u.r = pad(a.r * abs(b) + eps * u.norm());
    return u;
  }
  friend Poly operator*(double b, const Poly &a) { return a * b; }
  friend Poly operator*(const Poly &a, const Poly &b) {
    Poly u;
    double x[D] = {}, y[D] = {};
    for (int i = 0; i < K; i++) {
      x[degree[i]] += abs(a.c[i]);
      y[degree[i]] += abs(b.c[i]);
    }
    double na = 0, nb = 0, loss = 0;
    for (int i = 0; i < D; i++) {
      na += x[i];
      nb += y[i];
      for (int j = D - i; j < D; j++)
        loss += x[i] * y[j];
    }
    assert(na < cap && nb < cap);
    for (auto g : terms)
      u.c[g.k] += a.c[g.i] * b.c[g.j];
    u.r = pad(loss + a.r * (nb + b.r) + na * b.r + eps * na * nb);
    return u;
  }
  // Accumulate at most 265 exact-scalar multiples. Call finish() once
  // before bounding the result. The initial value is always zero or one.
  void addmul(double f, const Poly &v) {
    assert(abs(f) < cap);
    for (int k = 0; k < K; k++)
      c[k] += f * v.c[k];
    r += abs(f) * (v.r + eps * v.norm());
  }
  void finish() { r = pad(r + eps * norm()); }
};
struct C {
  Poly x, y;
  C(double a = 0) : x(a), y() {}
  C(Poly a, Poly b = 0) : x(a), y(b) {}
  C(Z a) : x(a.real()), y(a.imag()) {}
  Z mid() const { return Z(x.c[0], y.c[0]); }
  double top() const { return pad(x.top() + y.top()); }
  C trunc() const {
    C u = *this;
    u.x.r = u.y.r = 0;
    return u;
  }
  C inflate(double d) const {
    C u = *this;
    u.x.r = pad(u.x.r + d);
    u.y.r = pad(u.y.r + d);
    return u;
  }
  C operator-() const { return C(-x, -y); }
  friend C operator+(const C &a, const C &b) { return C(a.x + b.x, a.y + b.y); }
  friend C operator-(const C &a, const C &b) { return C(a.x - b.x, a.y - b.y); }
  friend C operator*(const C &a, const C &b) {
    return C(a.x * b.x - a.y * b.y, a.x * b.y + a.y * b.x);
  }
  friend C operator*(const C &a, double b) { return C(a.x * b, a.y * b); }
  friend C operator*(double b, const C &a) { return a * b; }
};
// Iteration gives an untrusted reciprocal predictor. Certify the residual.
C reciprocal(const C &v) {
  C x = Z(1) / v.mid();
  for (int i = 0; i < 2; i++)
    x = (x * (2. - v * x)).trunc();
  C e = 1. - v * x;
  assert(e.top() < .2);
  return x.inflate(pad(x.top() * e.top() / (1 - e.top())));
}
C operator/(const C &a, const C &b) { return a * reciprocal(b); }
C exp_model(const C &v) {
  Z z = v.mid() / 64.;
  assert(abs(z.real()) + abs(z.imag()) < .625);
  // Center computation uses small Taylor remainders and interval squaring.
  // The Taylor series at the center is bounded before any squaring.
  Z w = 1;
  for (int i = 20; i > 0; i--)
    w = 1. + w * z / double(i);
  C u = C(w).inflate(eps);
  for (int i = 0; i < 6; i++)
    u = u * u;
  C d = v;
  d.x.c[0] = d.y.c[0] = 0;
  auto t = d.top();
  assert(t < .5);
  C a = 1.;
  for (int i = 3; i > 0; i--)
    a = 1. + a * d * C(Poly(1. / i, eps));
  return u * a.inflate(pad(t * t * t * t / 12));
}
struct Mode {
  C r, L, q, db, dq;
  int dir;
};
Mode root(const C &a, const C &H, const C &B, bool out, bool complex_mode) {
  auto f = [&](const C &r) { return (r + H) * (r * r + r + B) - a * r; };
  auto df = [&](const C &r) { return r * r + r + B + (r + H) * (2 * r + 1.) - a; };
  Z z = complex_mode ? (out ? Z(.18, 3.) : Z(-.95, 2.7)) : (out ? -3.95 : 2.2);
  auto h = H.mid(), b = B.mid();
  for (int i = 0; i < 8; i++) {
    Z q = z * z + z + b;
    z -= ((z + h) * q - a.mid() * z) / (q + (z + h) * (2. * z + 1.) - a.mid());
  }
  C r = z;
  for (int i = 0; i < 2; i++)
    r = (r - f(r) / df(r)).trunc();
  // The equation is cubic. Contract around the last polynomial predictor
  // in the complex norm |Re| + |Im|. A real predictor gives a real root
  // by conjugation and uniqueness.
  C p = Z(1) / df(r).mid();
  double e = (p * f(r)).top();
  double rad = pad(2 * e);
  assert(rad < .01 && (1. - p * df(r.inflate(rad))).top() < .49);
  r = r.inflate(rad);
  if (!complex_mode) {
    assert(r.y.norm() == 0);
    r.y = Poly();
    assert(abs(r.x.c[0]) > r.x.tail());
  } else {
    assert(r.y.c[0] > r.y.tail() && abs(r.x.c[0]) > r.x.tail());
  }
  C L = r + H, db = -L / df(r);
  return {r, L, L / r, db, -H * db / (r * r), r.x.c[0] < 0 ? 1 : -1};
}
using VP = vector<Poly>;
using Controls = array<Poly, 4>;
// Even numbers of signed steps close directly. Odd counts use central inversion.
int seam(int rows) { return rows / 12 % 2 ? -1 : 1; }
struct System {
  int m, k;
  VP f, A;
  vector<vector<int>> nz;
  System(int m, int k) : m(m), k(k), f(m), A(m * m), nz(m) {}
  void set(int i, int j, const Poly &v) {
    A[i * m + j] = v;
    nz[j].push_back(i);
  }
  // Contracting-direction modal shooting. Points are on alternating
  // outward/inward diode sections. Seam signs allow both closures.
  void eval(const Controls &P, const VP &X) {
    const C a = P[0], h = P[1], g = P[2], B = X.back();
    const int n = m - 1;
    for (auto &v : nz)
      v.clear();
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
          C xx = su * (side(u) + L * C(X[u]) + q * C(X[u + 1])) + c * (q - 1.);
          C yy = sv * (side(v) + L * C(X[v]) + q * C(X[v + 1])) + c * (q - 1.);
          C E = exp_model(d * r * t);
          C z = E * xx - yy;
          C dx = su * (db * C(X[u]) + dq * C(X[u + 1])) + c * dq;
          C dy = sv * (db * C(X[v]) + dq * C(X[v + 1])) + c * dq;
          auto put = [&](int col, const C &s) {
            set(l + ix, col, s.x);
            if (ix)
              set(l + 2, col, s.y);
          };
          f[l + ix] = z.x;
          if (ix)
            f[l + 2] = z.y;
          put(u, su * E * L);
          put(u + 1, su * E * q);
          put(v, -sv * L);
          put(v + 1, -sv * q);
          put(l + 2, d * E * r * xx);
          put(n, E * (dx + d * db * t * xx) - dy);
        }
      }
    }
    f[n] = X[k] - P[3];
    set(n, k, 1.);
  }
  // Change only the differential at the seam (test multiplier -1).
  void flip() {
    for (int i = m - 4; i < m - 1; i++)
      for (int j = 0; j < 2; j++)
        A[i * m + j] = -A[i * m + j];
  }
};

// All preconditioners are untrusted. Only the residual and contraction
// tests below can certify invertibility.
V inverse(const System &s) {
  int m = s.m;
  V R(m * m), T(m * m);
  for (int i = 0; i < m * m; i++)
    R[i] = s.A[i].c[0];
  for (int i = 0; i < m; i++)
    T[i * m + i] = 1;
  for (int k = 0; k < m; k++) {
    int p = k;
    for (int j = k + 1; j < m; j++)
      if (abs(R[j * m + k]) > abs(R[p * m + k]))
        p = j;
    for (int j = 0; j < m; j++) {
      swap(R[k * m + j], R[p * m + j]);
      swap(T[k * m + j], T[p * m + j]);
    }
    assert(R[k * m + k] != 0 && isfinite(R[k * m + k]));
    double v = 1 / R[k * m + k];
    for (int j = 0; j < m; j++) {
      R[k * m + j] *= v;
      T[k * m + j] *= v;
    }
    for (int i = 0; i < m; i++)
      if (i != k) {
        double g = R[i * m + k];
        if (g != 0)
          for (int j = 0; j < m; j++) {
            R[i * m + j] -= g * R[k * m + j];
            T[i * m + j] -= g * T[k * m + j];
          }
      }
  }
  return T;
}
VP mul(const V &C, const VP &U) {
  int m = U.size();
  VP z(m);
  for (int i = 0; i < m; i++) {
    for (int j = 0; j < m; j++)
      z[i].addmul(C[i * m + j], U[j]);
    z[i].finish();
  }
  return z;
}
V bound(const VP &U) {
  V r;
  for (const auto &t : U)
    r.push_back(t.top());
  return r;
}
V err(const V &C, const System &s) {
  int m = s.m;
  V q(m * m);
  for (int j = 0; j < m; j++)
    for (int i = 0; i < m; i++) {
      Poly x(i == j ? 1. : 0.);
      for (int l : s.nz[j])
        x.addmul(-C[i * m + l], s.A[l * m + j]);
      x.finish();
      q[i * m + j] = x.top();
    }
  return q;
}
double ratio(const V &E, const V &b, const V &r, V *y = nullptr) {
  int m = b.size();
  double q = 0;
  for (int i = 0; i < m; i++) {
    double z = b[i];
    for (int j = 0; j < m; j++)
      z += E[i * m + j] * r[j];
    assert(r[i] >= 1.e-13 && r[i] < cap && z >= 0 && z < cap);
    if (y)
      (*y)[i] = pad(z);
    q = max(q, pad(z / r[i]));
  }
  return q;
}
V radius(const V &E, const V &b, double limit = 100) {
  int m = b.size();
  V r(m), y(m);
  for (int i = 0; i < m; i++)
    r[i] = 1.05 * b[i] + 1.e-13;
  for (int pass = 0; pass < 150; pass++) {
    double q = ratio(E, b, r, &y);
    if (q < .99)
      return r;
    for (int i = 0; i < m; i++) {
      r[i] = max(r[i], 1.025 * y[i]);
      if (!(r[i] < limit))
        throw runtime_error("radius diverges");
    }
  }
  throw runtime_error("radius");
}
#include "widths.hpp"

// Exclude both neutral signs on the duration faces. A zero in the
// last component would make the unbordered state matrix singular.
double border(System &s) {
  double q = 0;
  auto w = solve_linear(s, q);
  if (!sign_of(w.back()))
    throw runtime_error("border");
  return q;
}
struct Tube {
  int m, k;
  double c[5];
  V g, v;
  Tube(ifstream &f) {
    if (!(f >> m >> k))
      throw runtime_error("invalid input");
    assert(m >= 13 && m <= 265 && (m - 1) % 12 == 0 && k >= 0 && k < m - 1 && k % 3 == 2);
    for (double &a : c)
      f >> a;
    g.resize(m);
    v.resize(m * 4);
    for (double &a : g)
      f >> a;
    for (double &a : v)
      f >> a;
    assert(f && c[4] != 0.);
    for (double t : c)
      assert(abs(t) < cap);
    for (double t : g)
      assert(abs(t) < cap);
    for (double t : v)
      assert(abs(t) < cap);
  }
  double cell(const int *mesh, const int *idx, int face, ofstream &out, Width &width) {
    Controls Q;
    for (int j = 0; j < 4; j++) {
      double n = mesh[j];
      Q[j].c[0] = (2 * idx[j] + 1 - n) / n;
      Q[j].c[1 + j] = 1. / n;
      Q[j].r = eps;
    }
    if (face)
      Q[3] = face;
#ifdef CHUA_CLASSICAL_LINE
    assert(c[1] == 0 && c[2] == 0 && c[3] == 0);
    Controls P = {Poly(9.), Poly(-9. / 7, eps), Poly(18. / 7, eps), c[0]};
#else
    assert(c[1] != 0 || c[2] != 0 || c[3] != 0);
    Controls P = {Poly(9.0075, eps) + Q[0] * Poly(.0075, eps),
                  Poly(-1.285, eps) + Q[1] * Poly(.015, eps),
                  Poly(2.575, eps) + Q[2] * Poly(.005, eps), c[0]};
#endif
    for (int i = 0; i < 4; i++)
      P[3] = P[3] + Q[i] * c[i + 1];
    VP X(m);
    for (int i = 0; i < m; i++) {
      double z = g[i];
      for (int j = 0; j < 4; j++)
        z += v[4 * i + j] * Q[j].c[0];
      X[i] = z;
    }
    Controls P0 = P;
    for (auto &t : P0)
      t = t.c[0];
    System s(m, k);
    V C;
    for (int j = 0; j < 10; j++) {
      s.eval(P0, X);
      C = inverse(s);
      VP y = mul(C, s.f);
      double norm = 0;
      for (int p = 0; p < m; p++) {
        X[p].c[0] -= y[p].c[0];
        norm = max(norm, abs(y[p].c[0]));
      }
      if (norm < 1.e-10)
        break;
      if (j == 9)
        throw runtime_error("initial guess");
    }
    // Compute the center and three jet levels as floating-point guesses.
    for (int j = 1; j < D; j++) {
      s.eval(P, X);
      auto y = mul(C, s.f);
      for (int i = 0; i < m; i++)
        for (int l = 1; l < K; l++)
          if (degree[l] == j)
            X[i].c[l] = -y[i].c[l];
    }
    // The proof starts here. The coefficients in X are exact dyadics.
    // First bound C F(X). Re-evaluate the Jacobian on the wider tube
    // before accepting either of the two radii.
    s.eval(P, X);
    V b = bound(mul(C, s.f)), tol(m);
    double q = 1;
    V d;
    for (int j = 0; j < 6; j++) {
      if (j) {
        VP Y = X;
        for (int i = 0; i < m; i++)
          Y[i].r = tol[i];
        s.eval(P, Y);
      }
      auto E = err(C, s);
      d = radius(E, b);
      bool ok = true;
      for (int i = 0; i < m; i++)
        if (!(d[i] < tol[i]))
          ok = false;
      if (ok) {
        q = max(ratio(E, b, d), ratio(E, b, tol));
        if (q < 1.)
          break;
      }
      for (int i = 0; i < m; i++)
        tol[i] = 1.55 * d[i] + 1.e-12;
      if (j == 5)
        throw runtime_error("tube");
    }
    if (face) {
      q = max(q, border(s));
      s.flip();
      q = max(q, border(s));
    } else {
      width.audit(s, P, X, d);
    }
    assert(q < 1.);
    auto wr = [&](double v) {
      assert(abs(v) < cap);
      out.write(reinterpret_cast<char *>(&v), sizeof(double));
    };
    wr(q);
    for (int i = 0; i < m; i++) {
      for (double z : X[i].c)
        wr(z);
      wr(d[i]);
      wr(tol[i]);
    }
    return q;
  }
};
int main(int argc, char **argv) {
  static_assert(numeric_limits<double>::is_iec559 && sizeof(double) == 8 &&
                FLT_EVAL_METHOD == 0);
  assert(argc == 7 && fegetround() == FE_TONEAREST);
  int order = 1;
  assert(*reinterpret_cast<unsigned char *>(&order) == 1);
  volatile double x = numeric_limits<double>::min();
  assert(x / 2 > 0 && (x / 2) * 2 == x);
  init();
  ifstream f(argv[1]);
  Tube br(f);
  ofstream out(argv[2], ios::binary);
  int mesh[4], idx[4] = {};
  auto wr = [&](double v) { out.write(reinterpret_cast<char *>(&v), sizeof(double)); };
  for (int i = 0; i < 4; i++) {
    mesh[i] = stoi(argv[3 + i]);
    assert(mesh[i] >= 1 && mesh[i] < 10000);
    wr(mesh[i]);
  }
  wr(br.k);
  for (double v : br.c)
    wr(v);
  Width width;
  double maxq = 0;
  unsigned long long cells = 0;
  int edge = 0;
  try {
    // Body first, then the two three-dimensional faces. The gluing
    // verifier reads all three grids in lexicographic order.
    for (int face : {0, -1, 1}) {
      edge = face;
      for (idx[0] = 0; idx[0] < mesh[0]; idx[0]++)
        for (idx[1] = 0; idx[1] < mesh[1]; idx[1]++)
          for (idx[2] = 0; idx[2] < mesh[2]; idx[2]++)
            for (idx[3] = 0; idx[3] < (face ? 1 : mesh[3]); idx[3]++) {
              maxq = max(maxq, br.cell(mesh, idx, face, out, width));
              cells++;
            }
    }
  } catch (const runtime_error &e) {
    cerr << "cell " << cells << ", face " << edge << ", index ";
    for (int j : idx)
      cerr << j << ' ';
    cerr << " failed: " << e.what() << '\n';
    return 1;
  }
  out.close();
  assert(out.good());
  if (width.signs[0] != -1 || !width.signs[1])
    throw runtime_error("missing crossing");
  cout << setprecision(17) << cells << " " << maxq << " " << width.signs[0] << " "
       << width.signs[1] << " " << width.hits[0] << " " << width.hits[1] << " "
       << pad(width.maxv * abs(2 * br.c[4])) << "\n";
}

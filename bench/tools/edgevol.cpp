// Volume of a shape as its 3D edges bound it, whatever its parameter curves say.
//
// A volume integral over trimmed faces follows the parameter curves. In unclean files these lie up to a
// hundredth of a millimetre and more off the edges, and two readings of one file differ in them, so their volumes differ
// though surfaces and edges are the same. Here every boundary point is the foot of the edge's own point on the
// surface: the parameter curve is only where the search starts. The flux of a face is a line integral
// round its boundary (Green), the inner integral runs along u.
//
// One line per file: "<volume by the edges> <change when the steps are halved> <volume by the parameter curves>".
// Usage: edgevol a.(step|brep) [b ...]
#include <BRepAdaptor_Surface.hxx>
#include <BRepBndLib.hxx>
#include <BRepTools.hxx>
#include <BRep_Builder.hxx>
#include <BRep_Tool.hxx>
#include <Bnd_Box.hxx>
#include <Geom2dAdaptor_Curve.hxx>
#include <GeomAdaptor_Curve.hxx>
#include <GeomAdaptor_Surface.hxx>
#include <Geom_Surface.hxx>
#include <STEPControl_Reader.hxx>
#include <TColStd_Array1OfReal.hxx>
#include <TopExp_Explorer.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Edge.hxx>
#include <TopoDS_Face.hxx>
#include <cmath>
#include <cstdio>
#include <string>
#include <vector>
#include <algorithm>
static TopoDS_Shape load(const char* p) {
  std::string s(p);
  TopoDS_Shape sh;
  if (s.size() > 5 && (s.substr(s.size() - 5) == ".step" || s.substr(s.size() - 4) == ".stp")) {
    STEPControl_Reader r; r.ReadFile(p); r.TransferRoots(); sh = r.OneShape();
  } else { BRep_Builder b; BRepTools::Read(sh, p, b); }
  return sh;
}
static const double X[8] = {0.0950125098376374, 0.2816035507792589, 0.4580167776572274, 0.6178762444026438, 0.7554044083550030, 0.8656312023878318, 0.9445750230732326, 0.9894009349916499};
static const double W[8] = {0.1894506104550685, 0.1826034150449236, 0.1691565193950025, 0.1495959888165767, 0.1246289712555339, 0.0951585116824928, 0.0622535239386479, 0.0271524594117541};
struct Face {
  GeomAdaptor_Surface s;
  gp_XYZ o;
  std::vector<double> uk;
  double u0;
  double g(double u, double v) const {
    gp_Pnt p; gp_Vec du, dv; s.D1(u, v, p, du, dv);
    return (p.XYZ() - o).Dot(du.XYZ().Crossed(dv.XYZ())) / 3;
  }
  // The integral of g along u from u0 to u at v, in pieces between the surface's knots.
  double G(double u, double v, double step) const {
    double a = std::min(u0, u), b = std::max(u0, u), sum = 0;
    if (!(b > a)) return 0;
    std::vector<double> c{a};
    for (double k : uk) if (k > a && k < b) c.push_back(k);
    c.push_back(b);
    for (size_t i = 0; i + 1 < c.size(); i++) {
      int n = std::max(1, (int)std::ceil((c[i + 1] - c[i]) / step));
      double h = (c[i + 1] - c[i]) / n;
      for (int j = 0; j < n; j++) {
        double m = c[i] + (j + 0.5) * h;
        for (int q = 0; q < 8; q++) sum += W[q] * h / 2 * (g(m - X[q] * h / 2, v) + g(m + X[q] * h / 2, v));
      }
    }
    return u < u0 ? -sum : sum;
  }
};
// Foot of p on the surface next to (u, v): Gauss-Newton with the second derivatives, else the start.
static bool foot(const GeomAdaptor_Surface& s, const gp_Pnt& p, double& u, double& v) {
  double a = u, b = v;
  for (int i = 0; i < 30; i++) {
    gp_Pnt q; gp_Vec su, sv, suu, svv, suv; s.D2(a, b, q, su, sv, suu, svv, suv);
    gp_Vec d(p, q);
    double f = d.Dot(su), h = d.Dot(sv);
    double A = su.Dot(su) + d.Dot(suu), B = su.Dot(sv) + d.Dot(suv), C = sv.Dot(sv) + d.Dot(svv), D = A * C - B * B;
    if (!(std::fabs(D) > 1e-14 * su.SquareMagnitude() * sv.SquareMagnitude())) return false;
    double x = -(f * C - h * B) / D, y = -(h * A - f * B) / D;
    a += x; b += y;
    if (std::fabs(x) * su.Magnitude() + std::fabs(y) * sv.Magnitude() < 1e-13 * (1 + p.XYZ().Modulus())) {
      gp_Pnt e = s.Value(a, b), was = s.Value(u, v);
      if (e.Distance(p) > was.Distance(p) + 1e-12) return false;
      u = a; v = b; return true;
    }
  }
  return false;
}
static double flux(const TopoDS_Face& f0, const gp_XYZ& o, int fine, bool edges, int& lost) {
  TopoDS_Face f = TopoDS::Face(f0.Oriented(TopAbs_FORWARD));
  TopLoc_Location L;
  Handle(Geom_Surface) gs = BRep_Tool::Surface(f, L);
  if (!L.IsIdentity()) gs = Handle(Geom_Surface)::DownCast(gs->Transformed(L.Transformation()));
  Face F; F.s.Load(gs); F.o = o;
  double u1, u2, v1, v2; BRepTools::UVBounds(f, u1, u2, v1, v2);
  F.u0 = u1;
  double ustep = (u2 - u1) / (2 * fine);
  if (F.s.IsUPeriodic() || F.s.GetType() != GeomAbs_BSplineSurface) ustep = std::min(ustep, 0.8 * std::max(1.0, F.s.GetType() == GeomAbs_Plane ? 1e9 : 1.0) / fine);
  std::vector<double> vk;
  {
    int n = F.s.NbUIntervals(GeomAbs_CN); if (n > 1) { TColStd_Array1OfReal t(1, n + 1); F.s.UIntervals(t, GeomAbs_CN); for (int i = 2; i <= n; i++) F.uk.push_back(t(i)); }
    n = F.s.NbVIntervals(GeomAbs_CN); if (n > 1) { TColStd_Array1OfReal t(1, n + 1); F.s.VIntervals(t, GeomAbs_CN); for (int i = 2; i <= n; i++) vk.push_back(t(i)); }
  }
  double sum = 0;
  for (TopExp_Explorer x(f, TopAbs_EDGE); x.More(); x.Next()) {
    TopoDS_Edge e = TopoDS::Edge(x.Current());
    if (e.Orientation() != TopAbs_FORWARD && e.Orientation() != TopAbs_REVERSED) continue;
    double a, b, c, d;
    Handle(Geom2d_Curve) pc = BRep_Tool::CurveOnSurface(e, f, a, b);
    if (pc.IsNull()) { lost++; continue; }
    Handle(Geom_Curve) cu = BRep_Tool::Curve(e, c, d);
    bool own = edges && !cu.IsNull() && !BRep_Tool::Degenerated(e);
    Geom2dAdaptor_Curve pa(pc, a, b);
    std::vector<double> t{a, b};
    { int n = pa.NbIntervals(GeomAbs_CN); if (n > 1) { TColStd_Array1OfReal q(1, n + 1); pa.Intervals(q, GeomAbs_CN); for (int i = 2; i <= n; i++) t.push_back(q(i)); } }
    if (own) { GeomAdaptor_Curve ca(cu, c, d); int n = ca.NbIntervals(GeomAbs_CN); if (n > 1) { TColStd_Array1OfReal q(1, n + 1); ca.Intervals(q, GeomAbs_CN); for (int i = 2; i <= n; i++) if (q(i) > a && q(i) < b) t.push_back(q(i)); } }
    // Where the boundary crosses the surface's own knots in v (and in u) the integrand has a kink.
    for (int dir = 0; dir < 2; dir++) for (double k : dir ? F.uk : vk) {
      const int N = 64; double last = 0;
      for (int i = 0; i <= N; i++) {
        double q = a + (b - a) * i / N; gp_Pnt2d w = pa.Value(q); double y = (dir ? w.X() : w.Y()) - k;
        if (i && y * last < 0) { double l = a + (b - a) * (i - 1) / N, r = q; for (int j = 0; j < 40; j++) { double m = (l + r) / 2; gp_Pnt2d z = pa.Value(m); ((((dir ? z.X() : z.Y()) - k) * last > 0) ? l : r) = m; } t.push_back((l + r) / 2); }
        last = y;
      }
    }
    std::sort(t.begin(), t.end());
    double part = 0;
    for (size_t i = 0; i + 1 < t.size(); i++) {
      if (!(t[i + 1] - t[i] > 1e-14 * (b - a))) continue;
      bool line = pa.GetType() == GeomAbs_Line && F.s.GetType() == GeomAbs_Plane;
      int n = line ? 1 : (t.size() > 12 ? 1 : 4) * fine;
      double h = (t[i + 1] - t[i]) / n;
      for (int j = 0; j < n; j++) for (int q = 0; q < 16; q++) {
        double z = t[i] + (j + 0.5) * h + (q < 8 ? -X[q] : X[q - 8]) * h / 2, w = W[q % 8] * h / 2;
        gp_Pnt2d p; gp_Vec2d dp; pa.D1(z, p, dp);
        double u = p.X(), v = p.Y(), vt = dp.Y();
        if (own) {
          gp_Pnt P; gp_Vec T; cu->D1(z, P, T);
          if (!foot(F.s, P, u, v)) lost++;
          else {
            // How fast the foot moves: the derivative of the foot's own equations.
            gp_Pnt Q; gp_Vec su, sv, suu, svv, suv; F.s.D2(u, v, Q, su, sv, suu, svv, suv); gp_Vec D(P, Q);
            double A = su.Dot(su) + D.Dot(suu), B = su.Dot(sv) + D.Dot(suv), C = sv.Dot(sv) + D.Dot(svv);
            vt = (A * T.Dot(sv) - B * T.Dot(su)) / (A * C - B * B);
          }
        }
        part += w * vt * F.G(u, v, ustep);
      }
    }
    sum += e.Orientation() == TopAbs_REVERSED ? -part : part;
  }
  return f0.Orientation() == TopAbs_REVERSED ? -sum : sum;
}
static double volume(const TopoDS_Shape& s, int fine, bool edges, int& lost) {
  Bnd_Box b; BRepBndLib::Add(s, b); double x0, y0, z0, x1, y1, z1; b.Get(x0, y0, z0, x1, y1, z1);
  double v = 0;
  for (TopExp_Explorer e(s, TopAbs_SOLID); e.More(); e.Next()) {
    double one = 0;
    for (TopExp_Explorer f(e.Current(), TopAbs_FACE); f.More(); f.Next()) one += flux(TopoDS::Face(f.Current()), gp_XYZ((x0 + x1) / 2, (y0 + y1) / 2, (z0 + z1) / 2), fine, edges, lost);
    v += one;
  }
  return v;
}
int main(int argc, char** argv) {
  for (int i = 1; i < argc; i++) {
    TopoDS_Shape s = load(argv[i]);
    if (!TopExp_Explorer(s, TopAbs_SOLID).More()) { printf("nan nan nan 0\n"); continue; }
    int lost = 0, no = 0;
    double a = volume(s, 1, true, lost), c = volume(s, 2, true, no);
    printf("%.15g %.3g %.15g %d\n", c, std::fabs(c - a), volume(s, 1, false, no), lost);
    fflush(stdout);
  }
}

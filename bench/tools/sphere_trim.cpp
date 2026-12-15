// Diagnostic only. Replace one full circular trim on a sphere in memory.
// Run sphere_trim input.step (or input.brep). Never writes the shape.
#include <BRepGProp.hxx>
#include <BRepTools.hxx>
#include <BRep_Builder.hxx>
#include <BRep_Tool.hxx>
#include <ElSLib.hxx>
#include <GProp_GProps.hxx>
#include <Geom2dAPI_Interpolate.hxx>
#include <Geom2d_BSplineCurve.hxx>
#include <Geom2d_Curve.hxx>
#include <Geom_Circle.hxx>
#include <Geom_Curve.hxx>
#include <Geom_SphericalSurface.hxx>
#include <Geom_Surface.hxx>
#include <STEPControl_Reader.hxx>
#include <TopExp_Explorer.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Edge.hxx>
#include <TopoDS_Face.hxx>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <gp_Sphere.hxx>
#include <string>
static TopoDS_Shape load(const char* p) {
  std::string s(p);
  TopoDS_Shape sh;
  if (s.size() > 5 && (s.substr(s.size() - 5) == ".step" || s.substr(s.size() - 4) == ".stp")) {
    STEPControl_Reader r; r.ReadFile(p); r.TransferRoots(); sh = r.OneShape();
  } else { BRep_Builder b; BRepTools::Read(sh, p, b); }
  return sh;
}

static double volume(const TopoDS_Shape& shape) {
  GProp_GProps props;
  BRepGProp::VolumeProperties(shape, props, 1e-12);
  return props.Mass();
}

static bool probe(const TopoDS_Shape& shape, int n) {
  for (TopExp_Explorer f(shape, TopAbs_FACE); f.More(); f.Next()) {
    auto face = TopoDS::Face(f.Current());
    auto sphere = Handle(Geom_SphericalSurface)::DownCast(BRep_Tool::Surface(face));
    if (sphere.IsNull()) continue;
    for (TopExp_Explorer e(face, TopAbs_EDGE); e.More(); e.Next()) {
      auto edge = TopoDS::Edge(e.Current());
      double a, b;
      auto circle = Handle(Geom_Circle)::DownCast(BRep_Tool::Curve(edge, a, b));
      if (circle.IsNull() || std::abs(b - a - 2 * M_PI) > 1e-9) continue;
      if (BRep_Tool::IsClosed(edge, face)) continue;
      Handle(TColgp_HArray1OfPnt2d) points = new TColgp_HArray1OfPnt2d(1, n + 1);
      Handle(TColStd_HArray1OfReal) times = new TColStd_HArray1OfReal(1, n + 1);
      double gap = 0;
      for (int i = 0; i <= n; ++i) {
        double t = a + (b - a) * i / n, u, v;
        auto point = circle->Value(t);
        ElSLib::Parameters(sphere->Sphere(), point, u, v);
        // This probe assumes a single chart away from the seam and poles.
        if (std::abs(std::cos(v)) < 1e-8 ||
            (i && std::abs(points->Value(i).X() - u) > M_PI)) return false;
        gap = std::max(gap, point.Distance(sphere->Value(u, v)));
        points->SetValue(i + 1, gp_Pnt2d(u, v));
        times->SetValue(i + 1, t);
      }
      if (gap > 1e-9) return false;
      Geom2dAPI_Interpolate fit(points, times, false, 1e-12);
      fit.Perform();
      if (!fit.IsDone()) return false;
      double before = volume(shape);
      BRep_Builder().UpdateEdge(edge, fit.Curve(), face, BRep_Tool::Tolerance(edge));
      printf("%d intervals, gap %.6g, volume %.12f -> %.12f\n", n, gap, before, volume(shape));
      return true;
    }
  }
  return false;
}

int main(int argc, char** argv) {
  if (argc != 2) return 2;
  for (int n : {256, 1024}) {
    auto shape = load(argv[1]);
    if (shape.IsNull() || !probe(shape, n)) return 1;
  }
}

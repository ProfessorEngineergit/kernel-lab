// OCCT's STEP import with every parameter curve projected again from the edge's 3D curve
// (ShapeFix_Edge::FixAddPCurve, forced), then the tight volume and the largest distance between
// 3D curves and parameter curves. Tells whether a volume difference to another reading comes from
// the parameter curves OCCT made on import. Usage: reproj a.step
#include <BRepTools.hxx>
#include <BRep_Tool.hxx>
#include <BRepGProp.hxx>
#include <BRepLib.hxx>
#include <GProp_GProps.hxx>
#include <STEPControl_Reader.hxx>
#include <ShapeFix_Edge.hxx>
#include <ShapeBuild_Edge.hxx>
#include <ShapeAnalysis_Edge.hxx>
#include <TopExp_Explorer.hxx>
#include <TopoDS.hxx>
#include <cstdio>
static double vol(const TopoDS_Shape& s) {
  double v = 0;
  for (TopExp_Explorer e(s, TopAbs_SOLID); e.More(); e.Next()) {
    GProp_GProps g; BRepGProp::VolumeProperties(e.Current(), g, 1e-12); v += g.Mass();
  }
  return v;
}
static double worst(const TopoDS_Shape& s) {
  double m = 0;
  ShapeAnalysis_Edge sae;
  for (TopExp_Explorer f(s, TopAbs_FACE); f.More(); f.Next())
    for (TopExp_Explorer e(f.Current(), TopAbs_EDGE); e.More(); e.Next()) {
      double d = 0;
      if (sae.CheckSameParameter(TopoDS::Edge(e.Current()), TopoDS::Face(f.Current()), d, 400) || true)
        if (d > m) m = d;
    }
  return m;
}
int main(int argc, char** argv) {
  STEPControl_Reader r; r.ReadFile(argv[1]); r.TransferRoots(); TopoDS_Shape s = r.OneShape();
  printf("import: vol %.12g worst %.3e\n", vol(s), worst(s));
  ShapeFix_Edge sfe;
  int n = 0;
  for (TopExp_Explorer f(s, TopAbs_FACE); f.More(); f.Next())
    for (TopExp_Explorer e(f.Current(), TopAbs_EDGE); e.More(); e.Next()) {
      TopoDS_Edge ed = TopoDS::Edge(e.Current());
      if (BRep_Tool::Degenerated(ed)) continue;
      const TopoDS_Face& fc = TopoDS::Face(f.Current());
      if (BRep_Tool::IsClosed(ed, fc)) continue;
      double d = 0; ShapeAnalysis_Edge().CheckSameParameter(ed, fc, d, 400);
      if (d <= 10 * BRep_Tool::Tolerance(ed)) continue;
      printf("edge off by %.3e (tol %.1e)\n", d, BRep_Tool::Tolerance(ed));
      ShapeBuild_Edge().RemovePCurve(ed, fc);
      if (sfe.FixAddPCurve(ed, TopoDS::Face(f.Current()), BRep_Tool::IsClosed(ed, TopoDS::Face(f.Current())), 1e-7)) n++;
    }
  BRepLib::SameParameter(s, 1e-7, Standard_True);
  printf("reprojected %d: vol %.12g worst %.3e\n", n, vol(s), worst(s));
}

// OCCT's STEP import before and after OCCT's own repair (ShapeFix_Shape, then SameParameter):
// tight volume and the largest distance between 3D curves and parameter curves, to see whether a
// reference volume depends on parameter curves that miss their edges. Usage: fixvol a.step
#include <BRepGProp.hxx>
#include <BRepLib.hxx>
#include <BRep_Tool.hxx>
#include <GProp_GProps.hxx>
#include <STEPControl_Reader.hxx>
#include <ShapeAnalysis_Edge.hxx>
#include <ShapeFix_Shape.hxx>
#include <TopExp_Explorer.hxx>
#include <TopoDS.hxx>
#include <cstdio>
static double vol(const TopoDS_Shape& s) {
  double v = 0;
  for (TopExp_Explorer e(s, TopAbs_SOLID); e.More(); e.Next()) { GProp_GProps g; BRepGProp::VolumeProperties(e.Current(), g, 1e-12); v += g.Mass(); }
  return v;
}
static double worst(const TopoDS_Shape& s) {
  double m = 0;
  for (TopExp_Explorer f(s, TopAbs_FACE); f.More(); f.Next())
    for (TopExp_Explorer e(f.Current(), TopAbs_EDGE); e.More(); e.Next()) {
      double d = 0; ShapeAnalysis_Edge().CheckSameParameter(TopoDS::Edge(e.Current()), TopoDS::Face(f.Current()), d, 400);
      if (d > m) m = d;
    }
  return m;
}
int main(int argc, char** argv) {
  STEPControl_Reader r; r.ReadFile(argv[1]); r.TransferRoots(); TopoDS_Shape s = r.OneShape();
  printf("import  vol %.12g worst %.3e\n", vol(s), worst(s));
  Handle(ShapeFix_Shape) fx = new ShapeFix_Shape(s); fx->SetPrecision(1e-7); fx->SetMaxTolerance(1e-2); fx->Perform();
  TopoDS_Shape t = fx->Shape();
  printf("fixed   vol %.12g worst %.3e\n", vol(t), worst(t));
  BRepLib::SameParameter(t, 1e-7, Standard_True);
  printf("samepar vol %.12g worst %.3e\n", vol(t), worst(t));
}

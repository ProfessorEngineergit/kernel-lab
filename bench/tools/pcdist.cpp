// For each edge and each face it bounds: largest distance between the edge's 3D curve and its
// parameter curve on the face, sampled at 400 points; also the edge's own tolerance.
// Usage: pcdist a.(step|brep)
#include <BRepTools.hxx>
#include <BRep_Builder.hxx>
#include <BRep_Tool.hxx>
#include <Geom_Curve.hxx>
#include <Geom_Surface.hxx>
#include <Geom2d_Curve.hxx>
#include <STEPControl_Reader.hxx>
#include <TopExp.hxx>
#include <TopExp_Explorer.hxx>
#include <TopTools_IndexedMapOfShape.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Edge.hxx>
#include <TopoDS_Face.hxx>
#include <algorithm>
#include <cstdio>
#include <string>
static TopoDS_Shape load(const char* p) {
  std::string s(p);
  TopoDS_Shape sh;
  if (s.size() > 5 && (s.substr(s.size() - 5) == ".step" || s.substr(s.size() - 4) == ".stp")) {
    STEPControl_Reader r; r.ReadFile(p); r.TransferRoots(); sh = r.OneShape();
  } else { BRep_Builder b; BRepTools::Read(sh, p, b); }
  return sh;
}
int main(int, char** v) {
  TopoDS_Shape s = load(v[1]);
  TopTools_IndexedMapOfShape fm; TopExp::MapShapes(s, TopAbs_FACE, fm);
  for (int fi = 1; fi <= fm.Extent(); fi++) {
    TopoDS_Face f = TopoDS::Face(fm(fi));
    Handle(Geom_Surface) S = BRep_Tool::Surface(f);
    for (TopExp_Explorer e(f, TopAbs_EDGE); e.More(); e.Next()) {
      TopoDS_Edge ed = TopoDS::Edge(e.Current());
      double a, b, a2, b2;
      Handle(Geom_Curve) C = BRep_Tool::Curve(ed, a, b);
      Handle(Geom2d_Curve) P = BRep_Tool::CurveOnSurface(ed, f, a2, b2);
      if (C.IsNull() || P.IsNull()) { printf("face %d: missing curve\n", fi); continue; }
      double mx = 0;
      for (int k = 0; k <= 400; k++) {
        double t = a + (b - a) * k / 400.0;
        gp_Pnt2d uv = P->Value(t);
        mx = std::max(mx, C->Value(t).Distance(S->Value(uv.X(), uv.Y())));
      }
      printf("face %d %s edge tol %.2e range [%g,%g] pc range [%g,%g] max dist %.3e\n", fi, S->DynamicType()->Name(),
             BRep_Tool::Tolerance(ed), a, b, a2, b2, mx);
    }
  }
}

// Largest distance between an edge's curve and its parameter curve on each face, against the
// edge's tolerance: lists those above it.  edgedev in.brep [samples]
#include <BRep_Builder.hxx>
#include <BRepTools.hxx>
#include <BRep_Tool.hxx>
#include <TopExp_Explorer.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Edge.hxx>
#include <TopoDS_Face.hxx>
#include <Geom_Curve.hxx>
#include <Geom2d_Curve.hxx>
#include <Geom_Surface.hxx>
#include <cstdio>
#include <cstdlib>
int main(int c, char** v) {
  TopoDS_Shape s; BRep_Builder b;
  if (c < 2 || !BRepTools::Read(s, v[1], b)) return 1;
  int n = c > 2 ? atoi(v[2]) : 1000, f = 0, bad = 0;
  for (TopExp_Explorer x(s, TopAbs_FACE); x.More(); x.Next(), f++) {
    TopoDS_Face fc = TopoDS::Face(x.Current());
    Handle(Geom_Surface) sf = BRep_Tool::Surface(fc);
    for (TopExp_Explorer y(fc, TopAbs_EDGE); y.More(); y.Next()) {
      TopoDS_Edge e = TopoDS::Edge(y.Current());
      if (BRep_Tool::Degenerated(e)) continue;
      double a, z, a2, z2;
      Handle(Geom_Curve) k = BRep_Tool::Curve(e, a, z);
      Handle(Geom2d_Curve) p = BRep_Tool::CurveOnSurface(e, fc, a2, z2);
      if (k.IsNull() || p.IsNull()) continue;
      double m = 0, at = 0;
      for (int i = 0; i <= n; i++) {
        double t = a + (z - a) * i / n;
        gp_Pnt2d q = p->Value(t);
        double d = k->Value(t).Distance(sf->Value(q.X(), q.Y()));
        if (d > m) { m = d; at = (double)i / n; }
      }
      if (m > BRep_Tool::Tolerance(e)) {
        bad++;
        printf("face %d %s edge %s tol %.3e dev %.3e at %.4f pcurve %s\n", f, sf->DynamicType()->Name(), k->DynamicType()->Name(), BRep_Tool::Tolerance(e), m, at, p->DynamicType()->Name());
      }
    }
  }
  printf("%d uses above their tolerance\n", bad);
}

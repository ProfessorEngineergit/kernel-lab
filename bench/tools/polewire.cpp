// For each face that has a degenerated edge: the surface's parameter bounds and, per wire, each
// edge's orientation, degenerated flag and the end points of its parameter curve on the face.
// Usage: polewire a.brep
#include <BRepTools.hxx>
#include <BRep_Builder.hxx>
#include <BRep_Tool.hxx>
#include <BRepTools_WireExplorer.hxx>
#include <TopExp_Explorer.hxx>
#include <TopoDS.hxx>
#include <Geom2d_Curve.hxx>
#include <Geom_Surface.hxx>
#include <cstdio>
#include <algorithm>
int main(int c, char** v) {
  TopoDS_Shape s; BRep_Builder b; BRepTools::Read(s, v[1], b);
  int fi = 0;
  for (TopExp_Explorer fx(s, TopAbs_FACE); fx.More(); fx.Next(), fi++) {
    TopoDS_Face f = TopoDS::Face(fx.Current());
    bool deg = false;
    for (TopExp_Explorer ex(f, TopAbs_EDGE); ex.More(); ex.Next()) deg |= BRep_Tool::Degenerated(TopoDS::Edge(ex.Current()));
    if (!deg) continue;
    Handle(Geom_Surface) S = BRep_Tool::Surface(f);
    double u0, u1, v0, v1; S->Bounds(u0, u1, v0, v1);
    printf("face %d %s ori %d bounds u %g %g v %g %g\n", fi, S->DynamicType()->Name(), (int)f.Orientation(), u0, u1, v0, v1);
    for (TopExp_Explorer wx(f, TopAbs_WIRE); wx.More(); wx.Next()) {
      printf(" wire\n");
      for (BRepTools_WireExplorer we(TopoDS::Wire(wx.Current()), f); we.More(); we.Next()) {
        TopoDS_Edge e = we.Current();
        double a, bb; Handle(Geom2d_Curve) pc = BRep_Tool::CurveOnSurface(e, f, a, bb);
        gp_Pnt2d p = pc->Value(a), q = pc->Value(bb);
        if (e.Orientation() == TopAbs_REVERSED) std::swap(p, q);
        double mu = 1e300, Mu = -1e300, mv = 1e300, Mv = -1e300;
        for (int k = 0; k <= 400; k++) { gp_Pnt2d r = pc->Value(a + (bb - a) * k / 400.0); mu = std::min(mu, r.X()); Mu = std::max(Mu, r.X()); mv = std::min(mv, r.Y()); Mv = std::max(Mv, r.Y()); }
        printf("  range u %.7f %.7f v %.7f %.7f tol %g\n", mu, Mu, mv, Mv, BRep_Tool::Tolerance(e));
        printf("  %s %s (%.5f,%.5f) -> (%.5f,%.5f)\n", BRep_Tool::Degenerated(e) ? "DEG" : "edg", e.Orientation() == TopAbs_REVERSED ? "R" : "F", p.X(), p.Y(), q.X(), q.Y());
      }
    }
  }
}

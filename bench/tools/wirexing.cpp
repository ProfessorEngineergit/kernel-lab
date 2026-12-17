// For each face BRepCheck rejects: samples every edge's pcurve and reports 2D crossings between
// edges of one wire (away from shared ends), with the 3D points of both edges there.
#include <BRepTools.hxx>
#include <BRep_Builder.hxx>
#include <BRep_Tool.hxx>
#include <BRepCheck_Analyzer.hxx>
#include <BRepCheck_Face.hxx>
#include <TopExp_Explorer.hxx>
#include <TopoDS.hxx>
#include <BRepTools_WireExplorer.hxx>
#include <Geom2d_Curve.hxx>
#include <Geom_Surface.hxx>
#include <ShapeAnalysis_Wire.hxx>
#include <ShapeExtend_WireData.hxx>
#include <IntRes2d_SequenceOfIntersectionPoint.hxx>
#include <TColgp_SequenceOfPnt.hxx>
#include <TColStd_SequenceOfReal.hxx>
#include <TopExp.hxx>
#include <TopoDS_Vertex.hxx>
#include <BRepAdaptor_Curve.hxx>
#include <cstdio>
#include <vector>
int main(int argc, char** argv) {
  TopoDS_Shape s; BRep_Builder b;
  if (!BRepTools::Read(s, argv[1], b)) { printf("read fail\n"); return 1; }
  int n = argc > 2 ? atoi(argv[2]) : 400;
  int fi = 0;
  for (TopExp_Explorer fx(s, TopAbs_FACE); fx.More(); fx.Next(), fi++) {
    TopoDS_Face f = TopoDS::Face(fx.Current());
    BRepCheck_Analyzer an(f);
    if (an.IsValid()) continue;
    Handle(Geom_Surface) su = BRep_Tool::Surface(f);
    for (TopExp_Explorer wx(f, TopAbs_WIRE); wx.More(); wx.Next()) {
      TopoDS_Wire w = TopoDS::Wire(wx.Current());
      std::vector<std::vector<gp_Pnt2d>> pl; std::vector<TopoDS_Edge> es;
      for (TopExp_Explorer ex(w, TopAbs_EDGE); ex.More(); ex.Next()) {
        TopoDS_Edge e = TopoDS::Edge(ex.Current()); double a, c;
        Handle(Geom2d_Curve) pc = BRep_Tool::CurveOnSurface(e, f, a, c);
        std::vector<gp_Pnt2d> v;
        for (int i = 0; i <= n; i++) v.push_back(pc->Value(a + (c - a) * i / n));
        pl.push_back(v); es.push_back(e);
        {
          TopoDS_Vertex v1, v2; TopExp::Vertices(e, v1, v2);
          BRepAdaptor_Curve c3(e); double md = 0;
          for (int i = 0; i <= 50; i++) { double t = a + (c - a) * i / 50; gp_Pnt2d q = pc->Value(t); md = std::max(md, su->Value(q.X(), q.Y()).Distance(c3.Value(t))); }
          gp_Pnt2d qa = pc->Value(a), qc = pc->Value(c);
          printf("  vtol %.3g %.3g ", BRep_Tool::Tolerance(v1), BRep_Tool::Tolerance(v2)); printf("  e%zu tol %.3g curve %d pc-3d %.3g | start-v %.3g end-v %.3g\n", es.size() - 1, BRep_Tool::Tolerance(e), (int)c3.GetType(), md,
            su->Value(qa.X(), qa.Y()).Distance(BRep_Tool::Pnt(v1)), su->Value(qc.X(), qc.Y()).Distance(BRep_Tool::Pnt(v2)));
        }
      }
      printf("face %d wire edges %zu\n", fi, pl.size());
      {
        Handle(ShapeAnalysis_Wire) sa = new ShapeAnalysis_Wire(w, f, 1e-7);
        int ne = sa->NbEdges();
        for (int i = 1; i <= ne; i++) {
          IntRes2d_SequenceOfIntersectionPoint p2; TColgp_SequenceOfPnt p3;
          if (sa->CheckSelfIntersectingEdge(i, p2, p3)) printf("  SA self edge %d (%d pts)\n", i, p2.Length());
          for (int j = i + 1; j <= ne; j++) {
            IntRes2d_SequenceOfIntersectionPoint q2; TColgp_SequenceOfPnt q3; TColStd_SequenceOfReal er;
            if (sa->CheckIntersectingEdges(i, j, q2, q3, er)) for (int k = 1; k <= q2.Length(); k++) printf("  SA edges %d %d at uv (%.9g,%.9g) xyz (%.6f %.6f %.6f) err %g\n", i, j, q2(k).Value().X(), q2(k).Value().Y(), q3(k).X(), q3(k).Y(), q3(k).Z(), er(k));
          }
        }
      }
      for (size_t i = 0; i < pl.size(); i++) {
        printf("  edge %zu uv (%.6g,%.6g) -> (%.6g,%.6g)\n", i, pl[i][0].X(), pl[i][0].Y(), pl[i][n].X(), pl[i][n].Y());
      }
      auto cross = [](gp_Pnt2d p, gp_Pnt2d q, gp_Pnt2d r, gp_Pnt2d s, double& t, double& u) {
        double dx = q.X() - p.X(), dy = q.Y() - p.Y(), ex = s.X() - r.X(), ey = s.Y() - r.Y();
        double den = dx * ey - dy * ex; if (den == 0) return false;
        t = ((r.X() - p.X()) * ey - (r.Y() - p.Y()) * ex) / den;
        u = ((r.X() - p.X()) * dy - (r.Y() - p.Y()) * dx) / den;
        return t > 0 && t < 1 && u > 0 && u < 1;
      };
      for (size_t i = 0; i < pl.size(); i++) for (size_t j = i + 1; j < pl.size(); j++)
        for (int a = 0; a < n; a++) for (int c = 0; c < n; c++) {
          // Skip the segments at shared ends.
          if ((a == 0 || a == n - 1) && (c == 0 || c == n - 1)) continue;
          double t, u;
          if (cross(pl[i][a], pl[i][a + 1], pl[j][c], pl[j][c + 1], t, u)) {
            gp_Pnt2d m(pl[i][a].X() + t * (pl[i][a + 1].X() - pl[i][a].X()), pl[i][a].Y() + t * (pl[i][a + 1].Y() - pl[i][a].Y()));
            gp_Pnt p = su->Value(m.X(), m.Y());
            printf("  cross edges %zu seg %d / %zu seg %d at uv (%.9g,%.9g) xyz (%.6f,%.6f,%.6f)\n", i, a, j, c, m.X(), m.Y(), p.X(), p.Y(), p.Z());
          }
        }
    }
  }
}

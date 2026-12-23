// picks <brep>: the edges and faces of a solid as a person sees them, for tests that pick at random.
//   E x y z  length  kind  turn    middle, curve type, angle from one face to the other in degrees
//                                  (positive: convex, 0: smooth)
//   F x y z  nx ny nz  area  kind  a point inside the face, clear of its boundary, outward normal
#include <BRepAdaptor_Curve.hxx>
#include <BRepAdaptor_Surface.hxx>
#include <BRepBuilderAPI_MakeVertex.hxx>
#include <BRepClass_FaceClassifier.hxx>
#include <BRepExtrema_DistShapeShape.hxx>
#include <BRepGProp.hxx>
#include <BRepTools.hxx>
#include <BRep_Builder.hxx>
#include <BRep_Tool.hxx>
#include <GCPnts_AbscissaPoint.hxx>
#include <GProp_GProps.hxx>
#include <Geom2d_Curve.hxx>
#include <TopExp.hxx>
#include <TopExp_Explorer.hxx>
#include <TopTools_IndexedDataMapOfShapeListOfShape.hxx>
#include <TopTools_IndexedMapOfShape.hxx>
#include <TopoDS.hxx>
#include <cstdio>
#include <cmath>
static bool normal(const TopoDS_Face& f, double u, double v, gp_Pnt& p, gp_Vec& n) {
  BRepAdaptor_Surface s(f); gp_Vec a, b; s.D1(u, v, p, a, b); n = a.Crossed(b);
  if (n.Magnitude() < 1e-12) return false;
  n.Normalize(); if (f.Orientation() == TopAbs_REVERSED) n.Reverse();
  return true;
}
int main(int, char** argv) {
  TopoDS_Shape s; BRep_Builder b; if (!BRepTools::Read(s, argv[1], b)) return 1;
  TopTools_IndexedDataMapOfShapeListOfShape ef; TopExp::MapShapesAndAncestors(s, TopAbs_EDGE, TopAbs_FACE, ef);
  for (int i = 1; i <= ef.Extent(); i++) {
    TopoDS_Edge e = TopoDS::Edge(ef.FindKey(i)); if (BRep_Tool::Degenerated(e)) continue;
    const auto& l = ef(i); if (l.Extent() != 2 || l.First().IsSame(l.Last())) continue;
    BRepAdaptor_Curve c(e); double t = 0.5 * (c.FirstParameter() + c.LastParameter());
    gp_Vec n[2], d; gp_Pnt p; bool ok = true; int k = 0; gp_Vec in;
    for (auto it = l.cbegin(); it != l.cend(); ++it, ++k) {
      TopoDS_Face f = TopoDS::Face(*it); double u, v; gp_Pnt q; double a, z;
      Handle(Geom2d_Curve) pc = BRep_Tool::CurveOnSurface(e, f, a, z); if (pc.IsNull()) { ok = false; break; }
      pc->Value(t).Coord(u, v); ok = ok && normal(f, u, v, q, n[k]);
      if (k == 0) for (TopExp_Explorer x(f, TopAbs_EDGE); x.More(); x.Next()) if (x.Current().IsSame(e)) {
        c.D1(t, p, d); if (x.Current().Orientation() == TopAbs_REVERSED) d.Reverse();
        in = n[0].Crossed(d); // into the first face
      }
    }
    if (!ok) continue;
    double turn = n[0].Angle(n[1]) * 180 / M_PI; if (n[1].Dot(in) > 0) turn = -turn; if (std::fabs(turn) < 0.5) turn = 0;
    printf("E %.17g %.17g %.17g %.6g %d %.4g\n", p.X(), p.Y(), p.Z(), GCPnts_AbscissaPoint::Length(c), (int)c.GetType(), turn);
  }
  TopTools_IndexedMapOfShape fs; TopExp::MapShapes(s, TopAbs_FACE, fs);
  for (int i = 1; i <= fs.Extent(); i++) {
    TopoDS_Face f = TopoDS::Face(fs(i)); double u0, u1, v0, v1; BRepTools::UVBounds(f, u0, u1, v0, v1);
    BRepClass_FaceClassifier cl; double best = 0; gp_Pnt bp; gp_Vec bn;
    TopTools_IndexedMapOfShape es; TopExp::MapShapes(f, TopAbs_EDGE, es);
    BRep_Builder bb; TopoDS_Compound rim; bb.MakeCompound(rim); for (int k = 1; k <= es.Extent(); k++) if (!BRep_Tool::Degenerated(TopoDS::Edge(es(k)))) bb.Add(rim, es(k));
    for (int a = 0; a < 7; a++) for (int c = 0; c < 7; c++) {
      double u = u0 + (u1 - u0) * (a + 0.5) / 7, v = v0 + (v1 - v0) * (c + 0.5) / 7;
      cl.Perform(f, gp_Pnt2d(u, v), 1e-7); if (cl.State() != TopAbs_IN) continue;
      gp_Pnt p; gp_Vec n; if (!normal(f, u, v, p, n)) continue;
      BRepExtrema_DistShapeShape ds(BRepBuilderAPI_MakeVertex(p), rim); double d = ds.IsDone() && ds.NbSolution() ? ds.Value() : 0;
      if (d > best * 1.0001) { best = d; bp = p; bn = n; }
    }
    if (best <= 0) continue;
    GProp_GProps g; BRepGProp::SurfaceProperties(f, g);
    printf("F %.17g %.17g %.17g %.17g %.17g %.17g %.6g %d %.6g\n", bp.X(), bp.Y(), bp.Z(), bn.X(), bn.Y(), bn.Z(), g.Mass(), (int)BRepAdaptor_Surface(f).GetType(), best);
  }
}

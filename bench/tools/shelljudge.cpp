// shelljudge before.brep shell.brep t n x y z...: is the solid the shell of the one before?
//
// Random points of the solid before: one nearer than |t| to the faces that stay must lie in the
// shell. One further away must not, unless the nearest place is an edge or a corner, where the
// walls are continued until they meet. For shells inwards. The points x y z name the opened faces.
// Prints the points tried, the share that lies on the wrong side, and the first of these.
#include <BRepAdaptor_Surface.hxx>
#include <BRepBuilderAPI_MakeVertex.hxx>
#include <BRepBndLib.hxx>
#include <BRepClass3d_SolidClassifier.hxx>
#include <BRepExtrema_DistShapeShape.hxx>
#include <BRepLProp_SLProps.hxx>
#include <BRepTools.hxx>
#include <BRep_Builder.hxx>
#include <BRep_Tool.hxx>
#include <Bnd_Box.hxx>
#include <GeomAPI_ProjectPointOnSurf.hxx>
#include <TopExp_Explorer.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Compound.hxx>
#include <cstdio>
#include <cstdlib>
#include <random>
#include <vector>

static TopoDS_Shape read(const char* p) {
  TopoDS_Shape s;
  BRep_Builder b;
  if (!BRepTools::Read(s, p, b)) { std::printf("cannot read %s\n", p); std::exit(1); }
  return s;
}

int main(int argc, char** argv) {
  if (argc < 8) return 2;
  TopoDS_Shape a = read(argv[1]), b = read(argv[2]);
  double t = std::fabs(std::atof(argv[3]));
  int n = std::atoi(argv[4]);
  std::vector<TopoDS_Shape> open;
  for (int k = 5; k + 2 < argc; k += 3) {
    TopoDS_Vertex v = BRepBuilderAPI_MakeVertex(gp_Pnt(std::atof(argv[k]), std::atof(argv[k + 1]), std::atof(argv[k + 2])));
    double best = 1e99; TopoDS_Shape f;
    for (TopExp_Explorer e(a, TopAbs_FACE); e.More(); e.Next()) {
      BRepExtrema_DistShapeShape d(v, e.Current());
      if (d.IsDone() && d.Value() < best) { best = d.Value(); f = e.Current(); }
    }
    open.push_back(f);
  }
  TopoDS_Compound keep; BRep_Builder bb; bb.MakeCompound(keep);
  std::vector<TopoDS_Face> faces; std::vector<double> area;
  for (TopExp_Explorer e(a, TopAbs_FACE); e.More(); e.Next()) {
    bool gone = false;
    for (auto& f : open) gone |= f.IsSame(e.Current());
    if (!gone) { bb.Add(keep, e.Current()); faces.push_back(TopoDS::Face(e.Current())); }
  }
  std::mt19937 rng(7);
  std::uniform_real_distribution<double> u(0, 1);
  BRepClass3d_SolidClassifier in(a), sh(b);
  int tried = 0, thin = 0, thick = 0, shown = 0;
  // From places on the kept faces inwards, by up to twice the thickness.
  for (int k = 0; k < 60 * n && tried < n; k++) {
    const TopoDS_Face& f = faces[rng() % faces.size()];
    BRepAdaptor_Surface s(f);
    double u0, u1, v0, v1; BRepTools::UVBounds(f, u0, u1, v0, v1);
    BRepLProp_SLProps q(s, u0 + (u1 - u0) * u(rng), v0 + (v1 - v0) * u(rng), 1, 1e-9);
    if (!q.IsNormalDefined()) continue;
    double h = t * 2.0 * u(rng);
    gp_Pnt p = q.Value().Translated(gp_Vec(q.Normal()) * (f.Orientation() == TopAbs_REVERSED ? h : -h));
    in.Perform(p, 1e-7);
    if (in.State() != TopAbs_IN) continue;
    BRepExtrema_DistShapeShape d(BRepBuilderAPI_MakeVertex(p).Vertex(), keep);
    if (!d.IsDone()) continue;
    double w = d.Value();
    if (std::fabs(w - t) < 1e-3 * t) continue;
    bool corner = true;
    for (int i = 1; i <= d.NbSolution(); i++) corner &= d.SupportTypeShape2(i) != BRepExtrema_IsInFace;
    tried++;
    sh.Perform(p, 1e-7);
    bool inside = sh.State() == TopAbs_IN;
    if (sh.State() == TopAbs_ON) continue;
    bool bad = w < t ? !inside : inside && !corner;
    if (!bad) continue;
    (w < t ? thin : thick)++;
    if (shown++ < 4) std::printf("  %s at %.5g %.5g %.5g, distance %.4g of %.4g\n", w < t ? "missing" : "too much", p.X(), p.Y(), p.Z(), w, t);
  }
  std::printf("points %d missing %d too-much %d\n", tried, thin, thick);
}

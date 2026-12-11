// Volume of a solid read from STEP (OCCT import) or BREP, with the default and a tight
// integration, and per face (contribution of each face to the volume) for comparing two
// representations of one part. Usage: facevol a.(step|brep) [b.(step|brep)]
#include <BRepTools.hxx>
#include <BRep_Builder.hxx>
#include <BRep_Tool.hxx>
#include <BRepGProp.hxx>
#include <GProp_GProps.hxx>
#include <STEPControl_Reader.hxx>
#include <TopExp_Explorer.hxx>
#include <TopoDS.hxx>
#include <cstdio>
#include <algorithm>
#include <cmath>
#include <string>
#include <vector>
struct F { double v, a; gp_Pnt c; std::string k; };
static TopoDS_Shape load(const char* p) {
  std::string s(p);
  TopoDS_Shape sh;
  if (s.size() > 5 && (s.substr(s.size() - 5) == ".step" || s.substr(s.size() - 4) == ".stp")) {
    STEPControl_Reader r; r.ReadFile(p); r.TransferRoots(); sh = r.OneShape();
  } else { BRep_Builder b; BRepTools::Read(sh, p, b); }
  return sh;
}
static std::vector<F> faces(const TopoDS_Shape& s, double& tot, double& tight, double& err) {
  GProp_GProps g; BRepGProp::VolumeProperties(s, g); tot = g.Mass();
  GProp_GProps g2; err = BRepGProp::VolumeProperties(s, g2, 1e-12); tight = g2.Mass();
  std::vector<F> out;
  for (TopExp_Explorer e(s, TopAbs_FACE); e.More(); e.Next()) {
    GProp_GProps v, a; BRepGProp::VolumeProperties(e.Current(), v, 1e-12, Standard_False);
    BRepGProp::SurfaceProperties(e.Current(), a);
    out.push_back({v.Mass(), a.Mass(), a.CentreOfMass(), BRep_Tool::Surface(TopoDS::Face(e.Current()))->DynamicType()->Name()});
  }
  return out;
}
int main(int c, char** v) {
  double ta, tta, ea; auto A = faces(load(v[1]), ta, tta, ea);
  printf("a: %zu faces vol %.12g tight %.12g (err %.2e)\n", A.size(), ta, tta, ea);
  if (c < 3) return 0;
  double tb, ttb, eb; auto B = faces(load(v[2]), tb, ttb, eb);
  printf("b: %zu faces vol %.12g tight %.12g (err %.2e)\n", B.size(), tb, ttb, eb);
  printf("rel diff default %.3e tight %.3e\n", (tb - ta) / ta, (ttb - tta) / tta);
  // Match faces by centre and area; print the largest contribution differences.
  std::vector<std::pair<double, std::string>> d;
  for (auto& f : A) {
    int best = -1; double bd = 1e300;
    for (size_t j = 0; j < B.size(); j++) { double x = f.c.Distance(B[j].c) + fabs(f.a - B[j].a); if (x < bd) { bd = x; best = j; } }
    char buf[256]; snprintf(buf, 256, "%s area %.6g dv %.3e (match %.1e)", f.k.c_str(), f.a, B[best].v - f.v, bd);
    d.push_back({fabs(B[best].v - f.v), buf});
  }
  std::sort(d.begin(), d.end(), [](auto& x, auto& y) { return x.first > y.first; });
  for (size_t i = 0; i < d.size() && i < 6; i++) printf("  %s\n", d[i].second.c_str());
}

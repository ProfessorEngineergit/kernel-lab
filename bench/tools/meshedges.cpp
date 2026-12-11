// Meshes a B-rep with BRepMesh and lists mesh edges not shared by exactly two triangles
// (welded by exact float32 positions, as the bench checker does), with the faces they touch.
// Usage: meshedges x.brep [deflection] [angle] [solid index: that solid alone]
#include <BRepTools.hxx>
#include <BRep_Builder.hxx>
#include <BRep_Tool.hxx>
#include <BRepMesh_IncrementalMesh.hxx>
#include <Poly_Triangulation.hxx>
#include <TopExp_Explorer.hxx>
#include <TopoDS.hxx>
#include <map>
#include <array>
#include <vector>
#include <iostream>
#include <cstdlib>
int main(int argc, char** argv) {
  TopoDS_Shape s; BRep_Builder b;
  if (!BRepTools::Read(s, argv[1], b)) { std::cerr << "read fail\n"; return 1; }
  double d = argc > 2 ? atof(argv[2]) : 0.01;
  double ang = argc > 3 ? atof(argv[3]) : 0.5;
  if (argc > 4) {
    int want = atoi(argv[4]), k = 0;
    for (TopExp_Explorer e(s, TopAbs_SOLID); e.More(); e.Next(), k++) if (k == want) { s = e.Current(); break; }
  }
  BRepMesh_IncrementalMesh m(s, d, false, ang, false);
  std::map<std::array<float, 3>, int> ids;
  std::vector<std::array<float, 3>> pos;
  auto id = [&](const gp_Pnt& p) {
    std::array<float, 3> k{(float)p.X(), (float)p.Y(), (float)p.Z()};
    auto it = ids.find(k); if (it != ids.end()) return it->second;
    int n = pos.size(); ids[k] = n; pos.push_back(k); return n;
  };
  std::map<std::pair<int, int>, std::vector<std::pair<int, int>>> es; // edge -> (face, dir)
  int fi = 0;
  for (TopExp_Explorer e(s, TopAbs_FACE); e.More(); e.Next(), fi++) {
    TopoDS_Face f = TopoDS::Face(e.Current()); TopLoc_Location l;
    Handle(Poly_Triangulation) t = BRep_Tool::Triangulation(f, l);
    if (t.IsNull()) { std::cout << "face " << fi << " no mesh\n"; continue; }
    bool rev = f.Orientation() == TopAbs_REVERSED;
    for (int i = 1; i <= t->NbTriangles(); i++) {
      int a, bb, c; t->Triangle(i).Get(a, bb, c); if (rev) std::swap(bb, c);
      int v[3] = {id(t->Node(a).Transformed(l)), id(t->Node(bb).Transformed(l)), id(t->Node(c).Transformed(l))};
      if (v[0] == v[1] || v[1] == v[2] || v[0] == v[2]) continue;
      for (int k = 0; k < 3; k++) {
        int x = v[k], y = v[(k + 1) % 3];
        es[{std::min(x, y), std::max(x, y)}].push_back({fi, x < y ? 1 : -1});
      }
    }
  }
  int bad = 0;
  for (auto& [k, v] : es) {
    bool ok = v.size() == 2 && v[0].second != v[1].second;
    if (ok) continue;
    if (bad++ < 30) {
      auto& p = pos[k.first];
      auto& q = pos[k.second];
      std::cout << "edge at " << p[0] << " " << p[1] << " " << p[2] << " to " << q[0] << " " << q[1] << " " << q[2] << " uses";
      for (auto& [f, dir] : v) std::cout << " f" << f << (dir > 0 ? "+" : "-");
      std::cout << "\n";
    }
  }
  std::cout << bad << " bad mesh edges\n";
}

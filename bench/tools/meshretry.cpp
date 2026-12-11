// meshretry in.brep deflection out.bin
//
// Meshes a shape with BRepMesh (linear deflection as given, angular 0.2, absolute) and writes the
// triangles. OCCT's BRepMesh (7.6 native and the occt-wasm build) can leave a valid planar face
// without any triangle depending only on which edge its wire starts at (results.md 2026-12-11,
// case 590 split-oblique: 4 of 16 start edges fail, all 16 describe the same face). For a face
// left without triangles, the wire's edge order is rotated (same edges, same orientations, same
// geometry: the face is unchanged) and the whole shape is meshed again, up to the wire's edge
// count. Faces still without triangles stay so, and the mesh then stays open.
//
// Output: little-endian uint32 vertex count, float64 xyz per vertex, uint32 triangle count,
// uint32 index triples (oriented by face orientation). stdout: "rotated <n> unmeshed <m>".
#include <BRep_Builder.hxx>
#include <BRep_Tool.hxx>
#include <BRepMesh_IncrementalMesh.hxx>
#include <BRepTools.hxx>
#include <BRepTools_ReShape.hxx>
#include <Poly_Triangulation.hxx>
#include <TopExp_Explorer.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Face.hxx>
#include <TopoDS_Iterator.hxx>
#include <TopoDS_Wire.hxx>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <vector>

static std::vector<TopoDS_Face> unmeshed(const TopoDS_Shape& s) {
  std::vector<TopoDS_Face> out;
  for (TopExp_Explorer e(s, TopAbs_FACE); e.More(); e.Next()) {
    TopLoc_Location l;
    Handle(Poly_Triangulation) t = BRep_Tool::Triangulation(TopoDS::Face(e.Current()), l);
    if (t.IsNull() || t->NbTriangles() == 0) out.push_back(TopoDS::Face(e.Current()));
  }
  return out;
}

static TopoDS_Wire rotated(const TopoDS_Wire& w, int k) {
  std::vector<TopoDS_Shape> es;
  for (TopoDS_Iterator it(w, false, false); it.More(); it.Next()) es.push_back(it.Value());
  TopoDS_Wire r;
  BRep_Builder b;
  b.MakeWire(r);
  const int n = (int)es.size();
  for (int i = 0; i < n; i++) b.Add(r, es[(i + k) % n]);
  r.Closed(w.Closed());
  r.Orientation(w.Orientation());
  return r;
}

int main(int argc, char** argv) {
  if (argc < 4) { std::cerr << "usage: meshretry in.brep deflection out.bin\n"; return 2; }
  TopoDS_Shape s;
  BRep_Builder b;
  if (!BRepTools::Read(s, argv[1], b)) { std::cerr << "cannot read " << argv[1] << "\n"; return 1; }
  const double defl = atof(argv[2]);
  BRepMesh_IncrementalMesh(s, defl, false, 0.2, false);
  int rotations = 0;
  std::vector<TopoDS_Face> bad = unmeshed(s);
  for (int k = 1; !bad.empty() && k < 64; k++) {
    Handle(BRepTools_ReShape) rs = new BRepTools_ReShape;
    bool any = false;
    for (auto& f : bad)
      for (TopoDS_Iterator it(f, false, false); it.More(); it.Next()) {
        if (it.Value().ShapeType() != TopAbs_WIRE) continue;
        const TopoDS_Wire& w = TopoDS::Wire(it.Value());
        int n = 0;
        for (TopoDS_Iterator e(w); e.More(); e.Next()) n++;
        if (k >= n) continue;
        rs->Replace(w.Oriented(TopAbs_FORWARD), rotated(TopoDS::Wire(w.Oriented(TopAbs_FORWARD)), 1));
        any = true;
      }
    if (!any) break;
    s = rs->Apply(s);
    rotations++;
    BRepTools::Clean(s);
    BRepMesh_IncrementalMesh(s, defl, false, 0.2, false);
    bad = unmeshed(s);
  }
  std::vector<double> pos;
  std::vector<uint32_t> idx;
  for (TopExp_Explorer e(s, TopAbs_FACE); e.More(); e.Next()) {
    const TopoDS_Face& f = TopoDS::Face(e.Current());
    TopLoc_Location l;
    Handle(Poly_Triangulation) t = BRep_Tool::Triangulation(f, l);
    if (t.IsNull()) continue;
    const uint32_t base = (uint32_t)(pos.size() / 3);
    const gp_Trsf tr = l.Transformation();
    for (int i = 1; i <= t->NbNodes(); i++) {
      gp_Pnt p = t->Node(i).Transformed(tr);
      pos.push_back(p.X()); pos.push_back(p.Y()); pos.push_back(p.Z());
    }
    const bool rev = f.Orientation() == TopAbs_REVERSED;
    for (int i = 1; i <= t->NbTriangles(); i++) {
      int a, c, d;
      t->Triangle(i).Get(a, c, d);
      if (rev) std::swap(c, d);
      idx.push_back(base + a - 1); idx.push_back(base + c - 1); idx.push_back(base + d - 1);
    }
  }
  FILE* o = fopen(argv[3], "wb");
  if (!o) return 1;
  uint32_t nv = (uint32_t)(pos.size() / 3), nt = (uint32_t)(idx.size() / 3);
  fwrite(&nv, 4, 1, o); fwrite(pos.data(), 8, pos.size(), o);
  fwrite(&nt, 4, 1, o); fwrite(idx.data(), 4, idx.size(), o);
  fclose(o);
  std::cout << "rotated " << rotations << " unmeshed " << bad.size() << "\n";
  return 0;
}

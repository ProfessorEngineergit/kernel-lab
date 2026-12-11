// For each face that BRepCheck rejects: pairwise distance between its wires.
#include <BRepTools.hxx>
#include <BRep_Builder.hxx>
#include <BRepCheck_Analyzer.hxx>
#include <BRepCheck_Result.hxx>
#include <BRepCheck_ListOfStatus.hxx>
#include <BRepExtrema_DistShapeShape.hxx>
#include <TopExp_Explorer.hxx>
#include <TopoDS.hxx>
#include <iostream>
#include <vector>
int main(int c, char** v) {
  TopoDS_Shape s; BRep_Builder b; BRepTools::Read(s, v[1], b);
  BRepCheck_Analyzer an(s); int i = 0;
  for (TopExp_Explorer e(s, TopAbs_FACE); e.More(); e.Next(), i++) {
    Handle(BRepCheck_Result) r; try { r = an.Result(e.Current()); } catch (...) { continue; }
    bool bad = false;
    for (BRepCheck_ListIteratorOfListOfStatus it(r->Status()); it.More(); it.Next()) if (it.Value() != BRepCheck_NoError) bad = true;
    if (!bad) continue;
    std::vector<TopoDS_Shape> ws;
    for (TopExp_Explorer w(e.Current(), TopAbs_WIRE); w.More(); w.Next()) ws.push_back(w.Current());
    std::cout << "face " << i << " wires " << ws.size() << "\n";
    for (size_t a = 0; a < ws.size(); a++) for (size_t z = a + 1; z < ws.size(); z++) {
      BRepExtrema_DistShapeShape d(ws[a], ws[z]);
      if (d.Value() < 1e-3) { gp_Pnt p = d.PointOnShape1(1); std::cout << "  wires " << a << " " << z << " dist " << d.Value() << " at " << p.X() << "," << p.Y() << "," << p.Z() << "\n"; }
    }
  }
}

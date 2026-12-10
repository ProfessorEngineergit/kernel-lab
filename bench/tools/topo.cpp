// Per solid: edges by number of faces using them, and edges used twice in the same direction.
#include <BRepTools.hxx>
#include <BRep_Builder.hxx>
#include <BRep_Tool.hxx>
#include <TopExp.hxx>
#include <TopExp_Explorer.hxx>
#include <TopTools_IndexedDataMapOfShapeListOfShape.hxx>
#include <TopoDS.hxx>
#include <cstdio>
#include <map>
int main(int c, char** v) {
  TopoDS_Shape s; BRep_Builder b; BRepTools::Read(s, v[1], b);
  int si = 0;
  for (TopExp_Explorer e(s, TopAbs_SOLID); e.More(); e.Next(), si++) {
    TopTools_IndexedDataMapOfShapeListOfShape m;
    TopExp::MapShapesAndAncestors(e.Current(), TopAbs_EDGE, TopAbs_FACE, m);
    std::map<int, int> hist; int same = 0;
    for (int i = 1; i <= m.Extent(); i++) {
      int n = m(i).Extent();
      if (BRep_Tool::Degenerated(TopoDS::Edge(m.FindKey(i)))) continue;
      hist[n]++;
      if (n == 2) {
        // Orientation of the edge in each face (accounting for the face's orientation).
        int ori[2], k = 0;
        for (auto it = m(i).begin(); it != m(i).end(); ++it, k++) {
          for (TopExp_Explorer x(*it, TopAbs_EDGE); x.More(); x.Next())
            if (x.Current().IsSame(m.FindKey(i))) { ori[k] = x.Current().Orientation(); break; }
        }
        bool seam = m(i).First().IsSame(m(i).Last());
        if (!seam && ori[0] == ori[1]) {
          same++;
          gp_Pnt p = BRep_Tool::Pnt(TopExp::FirstVertex(TopoDS::Edge(m.FindKey(i))));
          if (same <= 3) printf("  same-direction edge at %g %g %g\n", p.X(), p.Y(), p.Z());
        }
      }
    }
    printf("solid %d:", si);
    for (auto& [n, k] : hist) printf(" %d faces: %d edges;", n, k);
    printf(" same-direction pairs %d\n", same);
  }
}

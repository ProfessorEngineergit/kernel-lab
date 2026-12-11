// Edges of one shell lying on edges of another shell of the same solid (shells must not touch).
#include <BRepTools.hxx>
#include <BRep_Builder.hxx>
#include <TopExp_Explorer.hxx>
#include <TopoDS.hxx>
#include <BRep_Tool.hxx>
#include <BRepAdaptor_Curve.hxx>
#include <BRepExtrema_DistShapeShape.hxx>
#include <iostream>
#include <vector>
int main(int c, char** v) {
  TopoDS_Shape s; BRep_Builder b; BRepTools::Read(s, v[1], b);
  for (TopExp_Explorer e(s, TopAbs_SOLID); e.More(); e.Next()) {
    std::vector<TopoDS_Shape> sh;
    for (TopExp_Explorer h(e.Current(), TopAbs_SHELL); h.More(); h.Next()) sh.push_back(h.Current());
    for (size_t i = 0; i < sh.size(); i++) for (size_t j = i + 1; j < sh.size(); j++) {
      BRepExtrema_DistShapeShape d(sh[i], sh[j]);
      std::cout << "shells " << i << " " << j << " distance " << d.Value() << "\n";
      for (TopExp_Explorer x(sh[j], TopAbs_EDGE); x.More(); x.Next()) {
        BRepAdaptor_Curve cv(TopoDS::Edge(x.Current()));
        gp_Pnt a = cv.Value(cv.FirstParameter()), z = cv.Value(cv.LastParameter()), m = cv.Value(0.5 * (cv.FirstParameter() + cv.LastParameter()));
        BRepExtrema_DistShapeShape dd(x.Current(), sh[i]);
        std::cout << "  edge of " << j << " (" << a.X() << "," << a.Y() << "," << a.Z() << ")->(" << z.X() << "," << z.Y() << "," << z.Z() << ") mid (" << m.X() << "," << m.Y() << "," << m.Z() << ") dist to shell " << i << ": " << dd.Value() << "\n";
      }
    }
  }
}

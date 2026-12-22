// voidclass in.brep
//
// For every solid with several shells: where the vertices of each inner shell lie relative to the
// first shell alone, by OCCT's solid classifier (the test behind BRepCheck's SubshapeNotInShape).
#include <BRepTools.hxx>
#include <BRep_Builder.hxx>
#include <BRep_Tool.hxx>
#include <Geom_Curve.hxx>
#include <TopoDS_Edge.hxx>
#include <BRepClass3d_SolidClassifier.hxx>
#include <TopExp_Explorer.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Iterator.hxx>
#include <TopoDS_Solid.hxx>
#include <iostream>
int main(int, char** v) {
  TopoDS_Shape s;
  BRep_Builder b;
  BRepTools::Read(s, v[1], b);
  for (TopExp_Explorer e(s, TopAbs_SOLID); e.More(); e.Next()) {
    int k = 0;
    TopoDS_Solid outer;
    BRepClass3d_SolidClassifier cl;
    for (TopoDS_Iterator it(e.Current()); it.More(); it.Next(), k++) {
      TopoDS_Solid one;
      b.MakeSolid(one);
      b.Add(one, it.Value());
      cl.Load(one);
      cl.PerformInfinitePoint(1e-7);
      std::cout << "shell " << k << " infinite point " << (cl.State() == TopAbs_OUT ? "out" : cl.State() == TopAbs_IN ? "in" : "on") << "\n";
      if (k == 0) { outer = one; continue; }
      cl.Load(outer);
      int in = 0, out = 0, on = 0;
      for (TopExp_Explorer x(it.Value(), TopAbs_VERTEX); x.More(); x.Next()) {
        cl.Perform(BRep_Tool::Pnt(TopoDS::Vertex(x.Current())), 1e-7);
        (cl.State() == TopAbs_IN ? in : cl.State() == TopAbs_OUT ? out : on)++;
      }
      // And points along its edges, where BRepCheck takes its test point.
      int ein = 0, eout = 0, eon = 0;
      for (TopExp_Explorer x(it.Value(), TopAbs_EDGE); x.More(); x.Next()) {
        double t0, t1;
        Handle(Geom_Curve) c = BRep_Tool::Curve(TopoDS::Edge(x.Current()), t0, t1);
        if (c.IsNull()) continue;
        for (int j = 1; j < 32; j++) {
          cl.Perform(c->Value(t0 + (t1 - t0) * j / 32.0), 1e-7);
          (cl.State() == TopAbs_IN ? ein : cl.State() == TopAbs_OUT ? eout : eon)++;
        }
      }
      std::cout << "shell " << k << " edge points in " << ein << " out " << eout << " on " << eon << "\n";
      std::cout << "shell " << k << " vertices in " << in << " out " << out << " on " << on << "\n";
    }
  }
}

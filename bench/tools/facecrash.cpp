// Runs BRepCheck on every face of a BREP file in a process of its own: which one makes it crash.
#include <BRepTools.hxx>
#include <BRep_Builder.hxx>
#include <BRepCheck_Analyzer.hxx>
#include <BRep_Tool.hxx>
#include <Geom_Surface.hxx>
#include <Geom_Curve.hxx>
#include <TopExp_Explorer.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Edge.hxx>
#include <TopoDS_Face.hxx>
#include <gp_Pnt.hxx>
#include <iostream>
#include <sys/wait.h>
#include <unistd.h>
int main(int, char** argv) {
  TopoDS_Shape s; BRep_Builder b;
  if (!BRepTools::Read(s, argv[1], b)) return 1;
  int k = 0;
  for (TopExp_Explorer e(s, TopAbs_FACE); e.More(); e.Next(), ++k) {
    TopoDS_Face f = TopoDS::Face(e.Current());
    pid_t p = fork();
    if (!p) { alarm(20); BRepCheck_Analyzer an(f); _exit(an.IsValid() ? 0 : 1); }
    int st = 0; waitpid(p, &st, 0);
    if (st == 0) continue;
    std::cout << "face " << k << (WIFSIGNALED(st) ? " crashes " : " invalid ") << BRep_Tool::Surface(f)->DynamicType()->Name() << "\n";
    for (TopExp_Explorer x(f, TopAbs_EDGE); x.More(); x.Next()) {
      TopoDS_Edge d = TopoDS::Edge(x.Current()); double u, v; auto c = BRep_Tool::Curve(d, u, v);
      if (c.IsNull()) { std::cout << "  pole\n"; continue; }
      gp_Pnt a = c->Value(u); gp_Pnt z = c->Value(v);
      std::cout << "  " << c->DynamicType()->Name() << " tol " << BRep_Tool::Tolerance(d) << " " << a.X() << "," << a.Y() << "," << a.Z() << " -> " << z.X() << "," << z.Y() << "," << z.Z() << "\n";
    }
  }
}

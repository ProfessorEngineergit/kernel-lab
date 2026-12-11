// Volume of each file's shape (all solids) with a tight integration (BRepGProp, relative
// accuracy 1e-12), one line per file: "<volume> <estimated relative error>". Files are STEP
// (read with OCCT's STEP reader) or BREP. Used by the checker for the 1e-9 volume checks: the
// default integration differs between OCCT versions and representations by up to ~1e-6.
// Usage: tightvol a.(step|brep) [b ...]
#include <BRepTools.hxx>
#include <BRep_Builder.hxx>
#include <BRepGProp.hxx>
#include <GProp_GProps.hxx>
#include <STEPControl_Reader.hxx>
#include <TopExp_Explorer.hxx>
#include <cstdio>
#include <string>
static TopoDS_Shape load(const char* p) {
  std::string s(p);
  TopoDS_Shape sh;
  if (s.size() > 5 && (s.substr(s.size() - 5) == ".step" || s.substr(s.size() - 4) == ".stp")) {
    STEPControl_Reader r; r.ReadFile(p); r.TransferRoots(); sh = r.OneShape();
  } else { BRep_Builder b; BRepTools::Read(sh, p, b); }
  return sh;
}
int main(int argc, char** argv) {
  for (int i = 1; i < argc; i++) {
    TopoDS_Shape s = load(argv[i]);
    double v = 0, err = 0; int n = 0;
    for (TopExp_Explorer e(s, TopAbs_SOLID); e.More(); e.Next(), n++) {
      GProp_GProps g; double r = BRepGProp::VolumeProperties(e.Current(), g, 1e-12);
      v += g.Mass(); if (r > err) err = r;
    }
    if (n == 0) printf("nan nan\n"); else printf("%.17g %.3g\n", v, err);
  }
}

// refspread a.step b.brep ...: is a file's volume a number at all? The volume of a closed solid does not
// depend on the point it is integrated about; where faces do not meet along their edges it does.
// Per file: the volume about the box's centre, and the lowest and highest of those about its corners.
#include <BRepBndLib.hxx>
#include <BRepGProp_Domain.hxx>
#include <BRepGProp_Face.hxx>
#include <BRepGProp_Vinert.hxx>
#include <BRepTools.hxx>
#include <BRep_Builder.hxx>
#include <Bnd_Box.hxx>
#include <STEPControl_Reader.hxx>
#include <TopExp_Explorer.hxx>
#include <TopoDS.hxx>
#include <algorithm>
#include <cstdio>
#include <string>
int main(int c, char** v) {
  for (int i = 1; i < c; i++) {
    std::string f = v[i];
    TopoDS_Shape s;
    if (f.size() > 5 && f.substr(f.size() - 5) == ".brep") {
      BRep_Builder b;
      BRepTools::Read(s, f.c_str(), b);
    } else {
      STEPControl_Reader r;
      r.ReadFile(f.c_str());
      r.TransferRoots();
      s = r.OneShape();
    }
    if (s.IsNull()) { puts("nan nan nan"); continue; }
    Bnd_Box bb;
    BRepBndLib::Add(s, bb);
    double x[6];
    bb.Get(x[0], x[1], x[2], x[3], x[4], x[5]);
    // BRepGProp::VolumeProperties always integrates about the solid's rough middle: face by face instead.
    auto vol = [&](gp_Pnt p) {
      double sum = 0;
      for (TopExp_Explorer x(s, TopAbs_FACE); x.More(); x.Next()) {
        const TopoDS_Face& f = TopoDS::Face(x.Current());
        BRepGProp_Face bf(f);
        BRepGProp_Domain d(f);
        BRepGProp_Vinert g(bf, d, p, 1e-9);
        sum += g.Mass();
      }
      return sum;
    };
    double m = vol(gp_Pnt((x[0] + x[3]) / 2, (x[1] + x[4]) / 2, (x[2] + x[5]) / 2)), lo = m, hi = m;
    for (int k = 0; k < 8; k++) {
      double w = vol(gp_Pnt(x[k & 1 ? 3 : 0], x[k & 2 ? 4 : 1], x[k & 4 ? 5 : 2]));
      lo = std::min(lo, w);
      hi = std::max(hi, w);
    }
    printf("%.10g %.10g %.10g spread %.3g\n", m, lo, hi, hi - lo);
  }
}

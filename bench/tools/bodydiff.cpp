// bodydiff a.brep b.brep: where two solids differ. What only the first holds and what only the second
// holds, piece by piece: volume, middle and box (OCCT's booleans).
#include <BRepAlgoAPI_Cut.hxx>
#include <BRepBndLib.hxx>
#include <BRepGProp.hxx>
#include <BRepTools.hxx>
#include <BRep_Builder.hxx>
#include <Bnd_Box.hxx>
#include <GProp_GProps.hxx>
#include <TopExp_Explorer.hxx>
#include <TopoDS.hxx>
#include <cstdio>

int main(int argc, char** argv) {
  if (argc < 3) return 2;
  TopoDS_Shape s[2];
  BRep_Builder b;
  for (int k = 0; k < 2; k++)
    if (!BRepTools::Read(s[k], argv[k + 1], b)) { std::printf("cannot read %s\n", argv[k + 1]); return 1; }
  for (int k = 0; k < 2; k++) {
    BRepAlgoAPI_Cut cut(s[k], s[1 - k]);
    if (!cut.IsDone()) { std::printf("only %d: the cut failed\n", k + 1); continue; }
    for (TopExp_Explorer x(cut.Shape(), TopAbs_SOLID); x.More(); x.Next()) {
      GProp_GProps p;
      BRepGProp::VolumeProperties(x.Current(), p, 1e-6);
      if (std::abs(p.Mass()) < 1e-6) continue;
      Bnd_Box bx;
      BRepBndLib::AddOptimal(x.Current(), bx, false, false);
      double v[6];
      bx.Get(v[0], v[1], v[2], v[3], v[4], v[5]);
      gp_Pnt c = p.CentreOfMass();
      std::printf("only %d: volume %.6g middle %.4g %.4g %.4g box %.4g %.4g %.4g .. %.4g %.4g %.4g\n", k + 1, p.Mass(), c.X(), c.Y(), c.Z(), v[0], v[1], v[2], v[3], v[4], v[5]);
    }
  }
}

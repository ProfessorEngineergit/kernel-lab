// Writes a STEP or BREP model as IGES, for testing the importer: loose trimmed surfaces (mode 0,
// entity 144) or solids (mode 1, entity 186). Usage: step2iges in.(step|brep) out.iges [mode] [unit]
#include <BRepTools.hxx>
#include <BRep_Builder.hxx>
#include <IGESControl_Controller.hxx>
#include <IGESControl_Writer.hxx>
#include <STEPControl_Reader.hxx>
#include <cstdlib>
#include <iostream>
#include <string>
int main(int argc, char** argv) {
  if (argc < 3) return 2;
  std::string s(argv[1]);
  TopoDS_Shape sh;
  if (s.find(".st") != std::string::npos && s.find(".brep") == std::string::npos) {
    STEPControl_Reader r; r.ReadFile(argv[1]); r.TransferRoots(); sh = r.OneShape();
  } else { BRep_Builder b; BRepTools::Read(sh, argv[1], b); }
  if (sh.IsNull()) return 1;
  IGESControl_Controller::Init();
  IGESControl_Writer w(argc > 4 ? argv[4] : "MM", argc > 3 ? atoi(argv[3]) : 0);
  if (!w.AddShape(sh)) return 1;
  w.ComputeModel();
  return w.Write(argv[2]) ? 0 : 1;
}

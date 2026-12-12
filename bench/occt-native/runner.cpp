// Native OCCT baseline runner (OCCT 7.6 from Ubuntu, LGPL-2.1 with the OCCT exception).
// Reads one program in a flat text form (written by bench/src/drivers/occt-native.ts) on stdin,
// runs it, times the timed step, writes the result as BREP (and a mesh for `tessellate`).
// Prints "ok <median ms> <reps>" or "error <message>" or "unsupported <message>".

#include <BRepAlgoAPI_Common.hxx>
#include <BRepAlgoAPI_Cut.hxx>
#include <BRepAlgoAPI_Defeaturing.hxx>
#include <BRepAlgoAPI_Fuse.hxx>
#include <BRepAlgoAPI_Splitter.hxx>
#include <BRepBuilderAPI_MakeEdge.hxx>
#include <BRepBuilderAPI_MakeFace.hxx>
#include <BRepBuilderAPI_MakeVertex.hxx>
#include <BRepBuilderAPI_MakeWire.hxx>
#include <BRepBuilderAPI_Transform.hxx>
#include <BRepBuilderAPI_GTransform.hxx>
#include <BRepExtrema_DistShapeShape.hxx>
#include <BRepFilletAPI_MakeChamfer.hxx>
#include <BRepFilletAPI_MakeFillet.hxx>
#include <BRepLib.hxx>
#include <BRepMesh_IncrementalMesh.hxx>
#include <BRepOffsetAPI_DraftAngle.hxx>
#include <BRepOffsetAPI_MakePipe.hxx>
#include <BRepOffsetAPI_MakePipeShell.hxx>
#include <BRepOffsetAPI_MakeThickSolid.hxx>
#include <BRepOffsetAPI_ThruSections.hxx>
#include <BRepOffset_MakeOffset.hxx>
#include <BRepPrimAPI_MakeBox.hxx>
#include <BRepPrimAPI_MakePrism.hxx>
#include <BRepPrimAPI_MakeRevol.hxx>
#include <BRepPrimAPI_MakeSphere.hxx>
#include <BRepTools.hxx>
#include <BRep_Builder.hxx>
#include <BRep_Tool.hxx>
#include <BRepBndLib.hxx>
#include <Bnd_Box.hxx>
#include <GC_MakeArcOfCircle.hxx>
#include <GC_MakeArcOfEllipse.hxx>
#include <Geom2d_Line.hxx>
#include <Geom_BezierCurve.hxx>
#include <Geom_CylindricalSurface.hxx>
#include <IFSelect_ReturnStatus.hxx>
#include <LocOpe_DPrism.hxx>
#include <Poly_Triangulation.hxx>
#include <STEPControl_Reader.hxx>
#include <ShapeFix_Face.hxx>
#include <ShapeFix_Solid.hxx>
#include <BRepBuilderAPI_MakeSolid.hxx>
#include <TopTools_ListIteratorOfListOfShape.hxx>
#include <unistd.h>
#include <STEPControl_Writer.hxx>
#include <Standard_Failure.hxx>
#include <TColgp_Array1OfPnt.hxx>
#include <TopExp.hxx>
#include <TopExp_Explorer.hxx>
#include <TopTools_IndexedMapOfShape.hxx>
#include <TopTools_ListOfShape.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Compound.hxx>
#include <gp_Ax2.hxx>
#include <gp_Circ.hxx>
#include <gp_Elips.hxx>
#include <gp_Pln.hxx>
#include <gp_Trsf.hxx>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

struct Unsupported : std::runtime_error {
  using std::runtime_error::runtime_error;
};

static std::istringstream in;
static double num() { double v; if (!(in >> v)) throw std::runtime_error("parse: number"); return v; }
static int inum() { return (int)num(); }
static std::string word() { std::string s; if (!(in >> s)) throw std::runtime_error("parse: word"); return s; }
static gp_Pnt pnt() { double x = num(), y = num(), z = num(); return gp_Pnt(x, y, z); }
static gp_Dir dir() { double x = num(), y = num(), z = num(); return gp_Dir(x, y, z); }

struct Profile {
  gp_Pnt o; gp_Dir n, x, y;
  std::vector<std::vector<TopoDS_Edge>> loops;
  std::vector<std::vector<std::pair<double, double>>> samples;
};

static gp_Pnt W(const Profile& p, double u, double v) {
  return p.o.Translated(gp_Vec(p.x) * u + gp_Vec(p.y) * v);
}

static Profile readProfile() {
  if (word() != "P") throw std::runtime_error("parse: profile");
  Profile p;
  p.o = pnt(); p.n = dir(); gp_Dir xd = dir();
  p.y = p.n.Crossed(xd); p.x = p.y.Crossed(p.n);
  int nl = inum();
  for (int l = 0; l < nl; l++) {
    std::vector<TopoDS_Edge> edges;
    std::vector<std::pair<double, double>> smp;
    int ns = inum();
    for (int s = 0; s < ns; s++) {
      std::string k = word();
      if (k == "l") {
        double a = num(), b = num(), c = num(), d = num();
        edges.push_back(BRepBuilderAPI_MakeEdge(W(p, a, b), W(p, c, d)).Edge());
        smp.push_back({a, b});
      } else if (k == "a") {
        double a = num(), b = num(), c = num(), d = num(), e = num(), f = num();
        Handle(Geom_TrimmedCurve) arc = GC_MakeArcOfCircle(W(p, a, b), W(p, c, d), W(p, e, f)).Value();
        edges.push_back(BRepBuilderAPI_MakeEdge(arc).Edge());
        smp.push_back({a, b}); smp.push_back({c, d});
      } else if (k == "c") {
        double cx = num(), cy = num(), r = num();
        gp_Circ c(gp_Ax2(W(p, cx, cy), p.n), r);
        edges.push_back(BRepBuilderAPI_MakeEdge(c).Edge());
        for (int i = 0; i < 64; i++) smp.push_back({cx + r * cos(i * M_PI / 32), cy + r * sin(i * M_PI / 32)});
      } else if (k == "s") {
        int np = inum();
        std::vector<std::pair<double, double>> q(np);
        for (auto& t : q) { t.first = num(); t.second = num(); }
        for (int i = 0; i + 3 < np; i += 3) {
          TColgp_Array1OfPnt poles(1, 4);
          for (int j = 0; j < 4; j++) poles(j + 1) = W(p, q[i + j].first, q[i + j].second);
          edges.push_back(BRepBuilderAPI_MakeEdge(new Geom_BezierCurve(poles)).Edge());
          for (int j = 0; j < 3; j++) smp.push_back(q[i + j]);
        }
      } else if (k == "e") {
        double cx = num(), cy = num(), mx = num(), my = num(), minor = num(), from = num(), sweep = num();
        int whole = inum();
        double a = std::hypot(mx, my);
        gp_Dir xd2(gp_Vec(W(p, cx + mx, cy + my).XYZ() - W(p, cx, cy).XYZ()));
        gp_Elips el(gp_Ax2(W(p, cx, cy), p.n, xd2), a, minor);
        if (whole) edges.push_back(BRepBuilderAPI_MakeEdge(el).Edge());
        else edges.push_back(BRepBuilderAPI_MakeEdge(GC_MakeArcOfEllipse(el, from, from + sweep, true).Value()).Edge());
        smp.push_back({cx + mx, cy + my});
      } else throw std::runtime_error("parse: segment " + k);
    }
    p.loops.push_back(edges);
    p.samples.push_back(smp);
  }
  return p;
}

static TopoDS_Wire wireOf(const std::vector<TopoDS_Edge>& edges) {
  BRepBuilderAPI_MakeWire mw;
  for (auto& e : edges) mw.Add(e);
  if (!mw.IsDone()) throw std::runtime_error("wire");
  return mw.Wire();
}

static bool insidePoly(const std::vector<std::pair<double, double>>& poly, std::pair<double, double> q) {
  bool in = false;
  for (size_t i = 0, j = poly.size() - 1; i < poly.size(); j = i++) {
    auto a = poly[i], b = poly[j];
    if ((a.second > q.second) != (b.second > q.second) &&
        q.first < (b.first - a.first) * (q.second - a.second) / (b.second - a.second) + a.first) in = !in;
  }
  return in;
}

/** Outer loops become faces; loops directly inside them become holes. */
static TopoDS_Shape facesOf(const Profile& p) {
  size_t n = p.loops.size();
  std::vector<int> depth(n, 0), parent(n, -1);
  std::vector<std::vector<int>> cont(n);
  for (size_t i = 0; i < n; i++)
    for (size_t j = 0; j < n; j++)
      if (i != j && insidePoly(p.samples[j], p.samples[i][0])) cont[i].push_back((int)j);
  for (size_t i = 0; i < n; i++) depth[i] = (int)cont[i].size();
  for (size_t i = 0; i < n; i++) for (int j : cont[i]) if (depth[j] == depth[i] - 1) parent[i] = j;
  std::vector<TopoDS_Face> faces;
  for (size_t i = 0; i < n; i++) {
    if (depth[i] % 2) continue;
    BRepBuilderAPI_MakeFace mf(wireOf(p.loops[i]), true);
    if (!mf.IsDone()) throw std::runtime_error("face");
    TopoDS_Face f = mf.Face();
    for (size_t j = 0; j < n; j++) {
      if (parent[j] != (int)i) continue;
      mf.Add(wireOf(p.loops[j]));
    }
    // Let shape healing orient the outer boundary and the holes, whichever way they were drawn.
    ShapeFix_Face fix(mf.Face());
    fix.FixOrientation();
    fix.Perform();
    faces.push_back(fix.Face());
  }
  if (faces.size() == 1) return faces[0];
  BRep_Builder b; TopoDS_Compound c; b.MakeCompound(c);
  for (auto& f : faces) b.Add(c, f);
  return c;
}

static TopoDS_Shape nearest(const TopoDS_Shape& s, TopAbs_ShapeEnum type, const gp_Pnt& q) {
  TopTools_IndexedMapOfShape map;
  TopExp::MapShapes(s, type, map);
  TopoDS_Vertex v = BRepBuilderAPI_MakeVertex(q);
  double best = 1e300, second = 1e300; TopoDS_Shape pick;
  for (int i = 1; i <= map.Extent(); i++) {
    BRepExtrema_DistShapeShape d(map(i), v);
    double x = d.IsDone() ? d.Value() : 1e300;
    if (x < best) { second = best; best = x; pick = map(i); }
    else if (x < second) second = x;
  }
  if (second - best < 1e-7) throw std::runtime_error("ambiguous pick");
  return pick;
}

static std::vector<TopoDS_Shape> picks(const TopoDS_Shape& s, TopAbs_ShapeEnum type) {
  int n = inum();
  std::vector<gp_Pnt> pts;
  for (int i = 0; i < n; i++) pts.push_back(pnt());
  std::vector<TopoDS_Shape> out;
  for (auto& q : pts) out.push_back(nearest(s, type, q));
  return out;
}

/** What Bezier's kernel layer does after an operation that reports history: ask every input face. */
template <class Op>
static void history(Op& op, const std::vector<TopoDS_Shape>& inputs) {
  volatile size_t n = 0;
  for (auto& s : inputs) {
    for (TopExp_Explorer e(s, TopAbs_FACE); e.More(); e.Next()) {
      n += op.Modified(e.Current()).Extent();
      n += op.IsDeleted(e.Current()) ? 1 : 0;
    }
  }
}

struct Ctx {
  std::vector<TopoDS_Shape> shapes;
  std::vector<float> meshPos;
  std::vector<uint32_t> meshIdx;
};

static TopoDS_Shape transformed(const TopoDS_Shape& s, const gp_Trsf& t) {
  BRepBuilderAPI_Transform tr(s, t, true);
  history(tr, {s});
  return tr.Shape();
}

static TopoDS_Shape bigPlane(const TopoDS_Shape& s, const gp_Pnt& o, const gp_Dir& n) {
  Bnd_Box bb; BRepBndLib::Add(s, bb);
  double size = 4 * std::sqrt(bb.SquareExtent()) + 10;
  return BRepBuilderAPI_MakeFace(gp_Pln(o, n), -size, size, -size, size).Face();
}

static TopoDS_Shape runStep(const std::string& line, Ctx& c, const std::string& corpus) {
  in.clear(); in.str(line);
  std::string op = word();
  auto S = [&](int i) { return c.shapes.at(i); };
  if (op == "box") { gp_Pnt a = pnt(), b = pnt(); return BRepPrimAPI_MakeBox(a, b).Shape(); }
  if (op == "cylinder") {
    gp_Pnt b = pnt(); gp_Dir a = dir(); double r = num(), h = num();
    TopoDS_Edge e = BRepBuilderAPI_MakeEdge(gp_Circ(gp_Ax2(b, a), r)).Edge();
    TopoDS_Face f = BRepBuilderAPI_MakeFace(BRepBuilderAPI_MakeWire(e).Wire(), true).Face();
    return BRepPrimAPI_MakePrism(f, gp_Vec(a) * h).Shape();
  }
  if (op == "sphere") { gp_Pnt ce = pnt(); double r = num(); return BRepPrimAPI_MakeSphere(ce, r).Shape(); }
  if (op == "import") {
    std::string f = word();
    STEPControl_Reader rd;
    if (rd.ReadFile((corpus + "/" + f).c_str()) != IFSelect_RetDone) throw std::runtime_error("STEP read");
    rd.TransferRoots();
    return rd.OneShape();
  }
  if (op == "extrude") {
    Profile p = readProfile(); double d = num(), taper = num();
    TopoDS_Shape f = facesOf(p);
    BRepPrimAPI_MakePrism prism(f, gp_Vec(p.n) * d);
    if (taper == 0) return prism.Shape();
    // Taper: draft every side wall about the profile plane, walls leaning in for positive angles.
    gp_Dir pull = d > 0 ? p.n : p.n.Reversed();
    BRepOffsetAPI_DraftAngle da(prism.Shape());
    for (TopExp_Explorer e(f, TopAbs_EDGE); e.More(); e.Next()) {
      const TopTools_ListOfShape& side = prism.Generated(e.Current());
      for (TopTools_ListIteratorOfListOfShape it(side); it.More(); it.Next()) {
        if (it.Value().ShapeType() != TopAbs_FACE) continue;
        da.Add(TopoDS::Face(it.Value()), pull, taper * M_PI / 180, gp_Pln(p.o, pull));
        if (!da.AddDone()) throw std::runtime_error("taper: wall refused");
      }
    }
    da.Build();
    if (!da.IsDone()) throw std::runtime_error("taper failed");
    return da.Shape();
  }
  if (op == "revolve") {
    Profile p = readProfile(); gp_Pnt o = pnt(); gp_Dir a = dir(); double ang = num(), pitch = num();
    TopoDS_Shape f = facesOf(p);
    if (pitch != 0) {
      // Screw motion: sweep along a helix through the profile's first sample point, binormal = axis.
      auto s0 = p.samples[0][0];
      gp_Pnt q = W(p, s0.first, s0.second);
      gp_Vec rel(o, q);
      double along = rel.Dot(gp_Vec(a));
      gp_Pnt foot = o.Translated(gp_Vec(a) * along);
      double r = foot.Distance(q);
      gp_Dir xd(gp_Vec(foot, q));
      Handle(Geom_CylindricalSurface) cs = new Geom_CylindricalSurface(gp_Ax3(foot, a, xd), r);
      double turns = ang / (2 * M_PI);
      gp_Lin2d l(gp_Pnt2d(0, 0), gp_Dir2d(2 * M_PI, pitch));
      double len = turns * std::sqrt(4 * M_PI * M_PI + pitch * pitch);
      TopoDS_Edge he = BRepBuilderAPI_MakeEdge(new Geom2d_Line(l), cs, 0, len).Edge();
      BRepLib::BuildCurves3d(he);
      BRepOffsetAPI_MakePipeShell ps(BRepBuilderAPI_MakeWire(he).Wire());
      ps.SetMode(a);
      ps.Add(wireOf(p.loops[0]));
      ps.Build();
      if (!ps.IsDone()) throw std::runtime_error("helical sweep");
      ps.MakeSolid();
      return ps.Shape();
    }
    return BRepPrimAPI_MakeRevol(f, gp_Ax1(o, a), ang).Shape();
  }
  if (op == "loft") {
    int ruled = inum(), n = inum();
    BRepOffsetAPI_ThruSections ts(true, ruled != 0);
    for (int i = 0; i < n; i++) { Profile p = readProfile(); ts.AddWire(wireOf(p.loops[0])); }
    ts.Build();
    return ts.Shape();
  }
  if (op == "sweep") {
    Profile p = readProfile(); Profile path = readProfile();
    TopoDS_Shape f = facesOf(p);
    BRepOffsetAPI_MakePipe mp(wireOf(path.loops[0]), f);
    return mp.Shape();
  }
  if (op == "fuse" || op == "cut" || op == "intersect") {
    int a = inum(), b = inum();
    if (op == "fuse") { BRepAlgoAPI_Fuse f(S(a), S(b)); if (f.HasErrors()) throw std::runtime_error("fuse"); history(f, {S(a), S(b)}); return f.Shape(); }
    if (op == "cut") { BRepAlgoAPI_Cut f(S(a), S(b)); if (f.HasErrors()) throw std::runtime_error("cut"); history(f, {S(a), S(b)}); return f.Shape(); }
    BRepAlgoAPI_Common f(S(a), S(b)); if (f.HasErrors()) throw std::runtime_error("common"); history(f, {S(a), S(b)}); return f.Shape();
  }
  if (op == "cutMany") {
    int t = inum(), n = inum();
    TopTools_ListOfShape args, tools;
    args.Append(S(t));
    for (int i = 0; i < n; i++) tools.Append(S(inum()));
    BRepAlgoAPI_Cut cut;
    cut.SetArguments(args); cut.SetTools(tools); cut.Build();
    if (cut.HasErrors()) throw std::runtime_error("cut");
    history(cut, {S(t)});
    return cut.Shape();
  }
  if (op == "translate") {
    // The components read in order (argument evaluation order is unspecified in C++).
    int s = inum(); double x = num(), y = num(), z = num();
    gp_Trsf t; t.SetTranslation(gp_Vec(x, y, z)); return transformed(S(s), t);
  }
  if (op == "rotate") { int s = inum(); gp_Pnt o = pnt(); gp_Dir d = dir(); gp_Trsf t; t.SetRotation(gp_Ax1(o, d), num()); return transformed(S(s), t); }
  if (op == "mirror") { int s = inum(); gp_Pnt o = pnt(); gp_Dir d = dir(); gp_Trsf t; t.SetMirror(gp_Ax2(o, d)); return transformed(S(s), t); }
  if (op == "scale") { int s = inum(); gp_Pnt o = pnt(); gp_Trsf t; t.SetScale(o, num()); return transformed(S(s), t); }
  if (op == "split") {
    int s = inum(); gp_Pnt o = pnt(); gp_Dir n = dir();
    TopTools_ListOfShape args, tools;
    args.Append(S(s)); tools.Append(bigPlane(S(s), o, n));
    BRepAlgoAPI_Splitter sp; sp.SetArguments(args); sp.SetTools(tools); sp.Build();
    if (sp.HasErrors()) throw std::runtime_error("split");
    history(sp, {S(s)});
    return sp.Shape();
  }
  if (op == "fillet") {
    int s = inum(); double r = num();
    BRepFilletAPI_MakeFillet mf(S(s));
    for (auto& e : picks(S(s), TopAbs_EDGE)) mf.Add(r, TopoDS::Edge(e));
    mf.Build();
    if (!mf.IsDone()) throw std::runtime_error("fillet failed");
    history(mf, {S(s)});
    return mf.Shape();
  }
  if (op == "chamfer") {
    int s = inum(); double d = num();
    BRepFilletAPI_MakeChamfer mc(S(s));
    for (auto& e : picks(S(s), TopAbs_EDGE)) mc.Add(d, TopoDS::Edge(e));
    mc.Build();
    if (!mc.IsDone()) throw std::runtime_error("chamfer failed");
    history(mc, {S(s)});
    return mc.Shape();
  }
  if (op == "shell") {
    int s = inum(); double t = num();
    TopTools_ListOfShape faces;
    for (auto& f : picks(S(s), TopAbs_FACE)) faces.Append(f);
    BRepOffsetAPI_MakeThickSolid ts;
    ts.MakeThickSolidByJoin(S(s), faces, -t, 1e-3);
    if (!ts.IsDone()) throw std::runtime_error("shell failed");
    history(ts, {S(s)});
    return ts.Shape();
  }
  if (op == "draft") {
    int s = inum(); double ang = num(); gp_Dir pull = dir(); gp_Pnt neutral = pnt();
    BRepOffsetAPI_DraftAngle da(S(s));
    for (auto& f : picks(S(s), TopAbs_FACE)) {
      da.Add(TopoDS::Face(f), pull, ang, gp_Pln(neutral, pull));
      if (!da.AddDone()) throw std::runtime_error("draft: face refused");
    }
    da.Build();
    if (!da.IsDone()) throw std::runtime_error("draft failed");
    history(da, {S(s)});
    return da.Shape();
  }
  if (op == "offsetFaces") {
    int s = inum(); double d = num();
    BRepOffset_MakeOffset mo;
    mo.Initialize(S(s), 0.0, 1e-7, BRepOffset_Skin, Standard_False, Standard_False, GeomAbs_Intersection, Standard_False);
    for (auto& f : picks(S(s), TopAbs_FACE)) mo.SetOffsetOnFace(TopoDS::Face(f), d);
    mo.MakeOffsetShape();
    if (!mo.IsDone()) throw std::runtime_error("offset failed");
    TopoDS_Shape r = mo.Shape();
    if (TopExp_Explorer(r, TopAbs_SOLID).More()) return r;
    // The offset may come back as a closed shell: make it the solid it bounds.
    BRepBuilderAPI_MakeSolid ms;
    for (TopExp_Explorer e(r, TopAbs_SHELL); e.More(); e.Next()) ms.Add(TopoDS::Shell(e.Current()));
    ShapeFix_Solid fs(ms.Solid());
    fs.Perform();
    return fs.Solid();
  }
  if (op == "removeFaces") {
    int s = inum();
    BRepAlgoAPI_Defeaturing df;
    df.SetShape(S(s));
    for (auto& f : picks(S(s), TopAbs_FACE)) df.AddFaceToRemove(f);
    df.Build();
    if (df.HasErrors()) throw std::runtime_error("defeaturing failed");
    history(df, {S(s)});
    return df.Shape();
  }
  if (op == "stepRoundtrip") {
    int s = inum();
    STEPControl_Writer w;
    w.Transfer(S(s), STEPControl_AsIs);
    std::string tmp = "/dev/shm/occt-native-" + std::to_string(getpid()) + ".step";
    w.Write(tmp.c_str());
    STEPControl_Reader rd;
    if (rd.ReadFile(tmp.c_str()) != IFSelect_RetDone) throw std::runtime_error("STEP reread");
    rd.TransferRoots();
    std::remove(tmp.c_str());
    return rd.OneShape();
  }
  if (op == "tessellate") {
    int s = inum(); double lin = num(), ang = num();
    TopoDS_Shape sh = S(s);
    BRepMesh_IncrementalMesh m(sh, lin, false, ang, false);
    c.meshPos.clear(); c.meshIdx.clear();
    for (TopExp_Explorer e(sh, TopAbs_FACE); e.More(); e.Next()) {
      TopoDS_Face f = TopoDS::Face(e.Current());
      TopLoc_Location loc;
      Handle(Poly_Triangulation) tri = BRep_Tool::Triangulation(f, loc);
      if (tri.IsNull()) continue;
      uint32_t base = (uint32_t)(c.meshPos.size() / 3);
      for (int i = 1; i <= tri->NbNodes(); i++) {
        gp_Pnt q = tri->Node(i).Transformed(loc.Transformation());
        c.meshPos.push_back((float)q.X()); c.meshPos.push_back((float)q.Y()); c.meshPos.push_back((float)q.Z());
      }
      bool rev = f.Orientation() == TopAbs_REVERSED;
      for (int i = 1; i <= tri->NbTriangles(); i++) {
        int a, b, d; tri->Triangle(i).Get(a, b, d);
        if (rev) std::swap(b, d);
        c.meshIdx.push_back(base + a - 1); c.meshIdx.push_back(base + b - 1); c.meshIdx.push_back(base + d - 1);
      }
    }
    return sh;
  }
  throw std::runtime_error("unknown op " + op);
}

int main(int argc, char** argv) {
  std::ostringstream all; all << std::cin.rdbuf();
  std::string corpus = argc > 1 ? argv[1] : ".";
  std::string outBrep = argc > 2 ? argv[2] : "/dev/null";
  std::string outMesh = argc > 3 ? argv[3] : "";
  try {
    std::istringstream text(all.str());
    std::string head; std::getline(text, head);
    in.str(head);
    int maxReps = inum(); double budget = num(); int timed = inum(); int n = inum();
    std::vector<std::string> steps;
    for (int i = 0; i < n; i++) { std::string line; std::getline(text, line); steps.push_back(line); }
    Ctx c;
    c.shapes.resize(n);
    bool all = timed < 0;
    int last = all ? n - 1 : timed;
    if (!all) for (int i = 0; i < last; i++) c.shapes[i] = runStep(steps[i], c, corpus);
    std::vector<double> times;
    double spent = 0;
    TopoDS_Shape result;
    // A tessellation is stored on the shape and BRepMesh_IncrementalMesh then returns at once:
    // every repetition meshes a shape without one (cleaned outside the timing).
    bool mesh_step = !all && steps[last].rfind("tessellate", 0) == 0;
    for (int rep = 0; rep < maxReps; rep++) {
      if (mesh_step) for (auto& sh : c.shapes) if (!sh.IsNull()) BRepTools::Clean(sh);
      auto t0 = std::chrono::steady_clock::now();
      if (all) { for (int i = 0; i <= last; i++) c.shapes[i] = runStep(steps[i], c, corpus); result = c.shapes[last]; }
      else result = runStep(steps[last], c, corpus);
      double ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
      times.push_back(ms); spent += ms;
      if (spent > budget) break;
    }
    if (result.IsNull()) throw std::runtime_error("null result");
    std::sort(times.begin(), times.end());
    BRepTools::Write(result, outBrep.c_str());
    if (!outMesh.empty() && !c.meshIdx.empty()) {
      std::ofstream m(outMesh, std::ios::binary);
      uint32_t np = (uint32_t)c.meshPos.size(), ni = (uint32_t)c.meshIdx.size();
      m.write((char*)&np, 4); m.write((char*)&ni, 4);
      m.write((char*)c.meshPos.data(), np * 4); m.write((char*)c.meshIdx.data(), ni * 4);
    }
    std::printf("ok %.6f %zu\n", times[times.size() / 2], times.size());
  } catch (Unsupported& e) {
    std::printf("unsupported %s\n", e.what());
  } catch (Standard_Failure& e) {
    std::printf("error %s %s\n", e.DynamicType()->Name(), e.GetMessageString());
  } catch (std::exception& e) {
    std::printf("error %s\n", e.what());
  }
  return 0;
}

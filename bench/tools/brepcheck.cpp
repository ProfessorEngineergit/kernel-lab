// Prints BRepCheck statuses per sub-shape of a BREP file.
#include <BRepTools.hxx>
#include <BRep_Builder.hxx>
#include <BRepCheck_Analyzer.hxx>
#include <BRepCheck_Result.hxx>
#include <BRepCheck_ListOfStatus.hxx>
#include <BRepCheck_Status.hxx>
#include <TopExp_Explorer.hxx>
#include <TopoDS.hxx>
#include <BRep_Tool.hxx>
#include <GeomAdaptor_Surface.hxx>
#include <iostream>
#include <map>
static const char* nm(BRepCheck_Status s){
  switch(s){
#define C(x) case BRepCheck_##x: return #x;
  C(NoError) C(InvalidPointOnCurve) C(InvalidPointOnCurveOnSurface) C(InvalidPointOnSurface) C(No3DCurve) C(Multiple3DCurve) C(Invalid3DCurve) C(NoCurveOnSurface) C(InvalidCurveOnSurface) C(InvalidCurveOnClosedSurface) C(InvalidSameRangeFlag) C(InvalidSameParameterFlag) C(InvalidDegeneratedFlag) C(FreeEdge) C(InvalidMultiConnexity) C(InvalidRange) C(EmptyWire) C(RedundantEdge) C(SelfIntersectingWire) C(NoSurface) C(InvalidWire) C(RedundantWire) C(IntersectingWires) C(InvalidImbricationOfWires) C(EmptyShell) C(RedundantFace) C(InvalidImbricationOfShells) C(UnorientableShape) C(NotClosed) C(NotConnected) C(SubshapeNotInShape) C(BadOrientation) C(BadOrientationOfSubshape) C(InvalidPolygonOnTriangulation) C(InvalidToleranceValue) C(EnclosedRegion) C(CheckFail)
  default: return "?";}
}
int main(int argc,char**argv){
  TopoDS_Shape s; BRep_Builder b;
  if(!BRepTools::Read(s,argv[1],b)){std::cerr<<"read fail\n";return 1;}
  BRepCheck_Analyzer an(s);
  std::cout<<"valid "<<an.IsValid()<<"\n";
  std::map<std::string,int> cnt;
  TopAbs_ShapeEnum ts[]={TopAbs_VERTEX,TopAbs_EDGE,TopAbs_WIRE,TopAbs_FACE,TopAbs_SHELL,TopAbs_SOLID};
  for(auto t:ts){
    int fi=0;
    for(TopExp_Explorer e(s,t);e.More();e.Next()){
      Handle(BRepCheck_Result) r=an.Result(e.Current());
      if(r.IsNull())continue;
      // status of the shape itself and in context of its ancestors
      for(BRepCheck_ListIteratorOfListOfStatus it(r->Status());it.More();it.Next()) if(it.Value()!=BRepCheck_NoError){cnt[std::string(TopAbs::ShapeTypeToString(t))+" "+nm(it.Value())]++;
        if(t==TopAbs_FACE||t==TopAbs_WIRE) std::cout<<TopAbs::ShapeTypeToString(t)<<" "<<nm(it.Value())<<"\n";}
      for(r->InitContextIterator();r->MoreShapeInContext();r->NextShapeInContext())
        for(BRepCheck_ListIteratorOfListOfStatus it(r->StatusOnShape());it.More();it.Next()) if(it.Value()!=BRepCheck_NoError){
          cnt[std::string(TopAbs::ShapeTypeToString(t))+" in "+TopAbs::ShapeTypeToString(r->ContextualShape().ShapeType())+" "+nm(it.Value())]++;
          if(t==TopAbs_WIRE && r->ContextualShape().ShapeType()==TopAbs_FACE){auto S=BRep_Tool::Surface(TopoDS::Face(r->ContextualShape())); int ne=0; for(TopExp_Explorer x(e.Current(),TopAbs_EDGE);x.More();x.Next())ne++; std::cout<<"wire "<<nm(it.Value())<<" edges "<<ne<<" surf "<<S->DynamicType()->Name()<<"\n";}
          if(t==TopAbs_EDGE && argc>2){ const TopoDS_Edge& E=TopoDS::Edge(e.Current()); double f,l; auto c=BRep_Tool::Curve(E,f,l);
            std::cout<<"edge "<<nm(it.Value())<<" tol "<<BRep_Tool::Tolerance(E)<<" range "<<f<<" "<<l<<" curve "<<(c.IsNull()?"none":c->DynamicType()->Name());
            if(r->ContextualShape().ShapeType()==TopAbs_FACE){auto S=BRep_Tool::Surface(TopoDS::Face(r->ContextualShape())); std::cout<<" surf "<<S->DynamicType()->Name();}
            std::cout<<"\n";}
        }
    }
  }
  for(auto&kv:cnt) std::cout<<kv.second<<"  "<<kv.first<<"\n";
}

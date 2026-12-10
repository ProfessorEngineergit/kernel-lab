#include <BRepTools.hxx>
#include <BRep_Builder.hxx>
#include <BRepCheck_Analyzer.hxx>
#include <BRepCheck_Result.hxx>
#include <TopExp_Explorer.hxx>
#include <TopoDS.hxx>
#include <BRep_Tool.hxx>
#include <iostream>
#include <BRepTools.hxx>
#include <BRepAdaptor_Curve.hxx>
#include <BRepCheck_ListOfStatus.hxx>
int main(int argc,char**argv){
  TopoDS_Shape s; BRep_Builder b; BRepTools::Read(s,argv[1],b);
  BRepCheck_Analyzer an(s); int i=0;
  for(TopExp_Explorer e(s,TopAbs_FACE);e.More();e.Next(),i++){
    Handle(BRepCheck_Result) r; try{ r=an.Result(e.Current()); }catch(...){ std::cout<<"face "<<i<<" no result\n"; continue; } bool bad=false;
    for(BRepCheck_ListIteratorOfListOfStatus it(r->Status());it.More();it.Next()) if(it.Value()!=BRepCheck_NoError) bad=true;
    if(bad){ auto S=BRep_Tool::Surface(TopoDS::Face(e.Current())); std::cout<<"bad face index "<<i<<" "<<S->DynamicType()->Name()<<"\n";
      double u0,u1,v0,v1; BRepTools::UVBounds(TopoDS::Face(e.Current()),u0,u1,v0,v1); std::cout<<"  uv "<<u0<<" "<<u1<<" "<<v0<<" "<<v1<<"\n";
      for(TopExp_Explorer x(e.Current(),TopAbs_EDGE);x.More();x.Next()){
        Handle(BRepCheck_Result) re; try{ re=an.Result(x.Current()); }catch(...){} bool eb=false;
        try{ if(!re.IsNull()) for(BRepCheck_ListIteratorOfListOfStatus it(re->StatusOnShape(e.Current()));it.More();it.Next()) if(it.Value()!=BRepCheck_NoError) eb=true; }catch(...){}
        if(BRep_Tool::Degenerated(TopoDS::Edge(x.Current()))){ std::cout<<"  edge degenerated\n"; continue; }
        BRepAdaptor_Curve c(TopoDS::Edge(x.Current())); gp_Pnt a=c.Value(c.FirstParameter()), z=c.Value(c.LastParameter());
        std::cout<<"  edge "<<(eb?"BAD ":"ok  ")<<c.GetType()<<" ori "<<x.Current().Orientation()<<" tol "<<BRep_Tool::Tolerance(TopoDS::Edge(x.Current()))<<" ("<<a.X()<<","<<a.Y()<<","<<a.Z()<<") -> ("<<z.X()<<","<<z.Y()<<","<<z.Z()<<")\n";
      }
    }
  }
}

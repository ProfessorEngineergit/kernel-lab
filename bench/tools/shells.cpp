#include <BRepTools.hxx>
#include <BRep_Builder.hxx>
#include <TopExp_Explorer.hxx>
#include <TopoDS.hxx>
#include <BRep_Tool.hxx>
#include <GProp_GProps.hxx>
#include <BRepGProp.hxx>
#include <iostream>
int main(int c,char**v){TopoDS_Shape s;BRep_Builder b;BRepTools::Read(s,v[1],b);int si=0;
for(TopExp_Explorer e(s,TopAbs_SOLID);e.More();e.Next(),si++){GProp_GProps g;BRepGProp::VolumeProperties(e.Current(),g);std::cout<<"solid "<<si<<" vol "<<g.Mass()<<"\n";int hi=0;
 for(TopExp_Explorer h(e.Current(),TopAbs_SHELL);h.More();h.Next(),hi++){GProp_GProps g2;BRepGProp::VolumeProperties(h.Current(),g2);int nf=0;for(TopExp_Explorer f(h.Current(),TopAbs_FACE);f.More();f.Next())nf++;std::cout<<" shell "<<hi<<" ori "<<h.Current().Orientation()<<" faces "<<nf<<" vol "<<g2.Mass()<<"\n";
  if(c>2) for(TopExp_Explorer f(h.Current(),TopAbs_FACE);f.More();f.Next()){GProp_GProps a;BRepGProp::SurfaceProperties(f.Current(),a);auto p=a.CentreOfMass();std::cout<<"   face "<<BRep_Tool::Surface(TopoDS::Face(f.Current()))->DynamicType()->Name()<<" ori "<<f.Current().Orientation()<<" area "<<a.Mass()<<" c "<<p.X()<<","<<p.Y()<<","<<p.Z()<<"\n";}}}}

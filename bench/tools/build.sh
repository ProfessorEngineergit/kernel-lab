#!/bin/sh
# Native OCCT diagnostics (Ubuntu libocct-*-dev 7.6). Usage: tools/build.sh, then e.g.
#   tools/brepcheck out.brep   (BRepCheck per subshape)
#   tools/badface out.brep     (invalid faces, their edges and edge status)
#   tools/shells out.brep 1    (solids, shells, faces with area and centre)
#   tools/meshedges out.brep [defl] [ang]  (BRepMesh edges not shared by two triangles)
cd "$(dirname "$0")"
L="-lTKBRep -lTKTopAlgo -lTKG3d -lTKG2d -lTKMath -lTKernel -lTKGeomBase -lTKGeomAlgo"
for t in brepcheck badface shells; do g++ -w -O1 -std=c++17 $t.cpp -I/usr/include/opencascade $L -o $t || exit 1; done
g++ -w -O1 -std=c++17 meshedges.cpp -I/usr/include/opencascade $L -lTKMesh -o meshedges || exit 1

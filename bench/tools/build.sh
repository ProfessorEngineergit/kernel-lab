#!/bin/sh
# Native OCCT diagnostics (Ubuntu libocct-*-dev 7.6). Usage: tools/build.sh, then e.g.
#   tools/brepcheck out.brep   (BRepCheck per subshape)
#   tools/badface out.brep     (invalid faces, their edges and edge status)
#   tools/shells out.brep 1    (solids, shells, faces with area and centre)
#   tools/picks out.brep  (edges and faces to pick from, for tools/fuzz/history_fuzz.py)
#   tools/meshedges out.brep [defl] [ang]  (BRepMesh edges not shared by two triangles)
#   tools/meshretry in.brep defl out.bin  (BRepMesh, rotating wire starts of faces it skips; checker)
#   tools/tightvol a.step b.brep ...  (volume, tight integration; used by the checker)
#   tools/edgevol a.step b.brep ...  (volume of the solid its 3D edges bound; second reference of the checker)
#   tools/pcdist a.(step|brep)  (per face and edge: distance between 3D curve and parameter curve)
#   tools/polewire a.brep  (faces with a degenerated edge: per wire, edge orientation, parameter end points and ranges)
#   tools/wirexing a.brep [n]  (wires BRepCheck rejects: pcurve crossings, vertex gaps, ShapeAnalysis points)
#   tools/reproj a.step  (OCCT import with out-of-tolerance parameter curves projected again; volume)
#   tools/fixvol a.step  (OCCT import before and after ShapeFix_Shape and SameParameter: volume, worst pcurve)
#   tools/refspread a.step b.brep ...  (does a file's volume depend on the point it is integrated about?)
#   tools/voidclass out.brep  (inner shells against the outer one by OCCT's solid classifier)
cd "$(dirname "$0")"
L="-lTKBRep -lTKTopAlgo -lTKG3d -lTKG2d -lTKMath -lTKernel -lTKGeomBase -lTKGeomAlgo"
for t in brepcheck badface shells facecrash; do g++ -w -O1 -std=c++17 $t.cpp -I/usr/include/opencascade $L -o $t || exit 1; done
g++ -w -O1 -std=c++17 meshedges.cpp -I/usr/include/opencascade $L -lTKMesh -o meshedges || exit 1
g++ -w -O2 -std=c++17 edgedev.cpp -I/usr/include/opencascade $L -o edgedev || exit 1
g++ -O2 -std=c++17 meshretry.cpp -I/usr/include/opencascade $L -lTKMesh -o meshretry || exit 1
g++ -w -O1 -std=c++17 tightvol.cpp -I/usr/include/opencascade $L -lTKSTEP -lTKXSBase -lTKShHealing -lTKSTEPBase -lTKSTEPAttr -lTKSTEP209 -o tightvol || exit 1
g++ -w -O2 -std=c++17 edgevol.cpp -I/usr/include/opencascade $L -lTKSTEP -lTKXSBase -lTKShHealing -lTKSTEPBase -lTKSTEPAttr -lTKSTEP209 -o edgevol || exit 1
g++ -w -O1 -std=c++17 pcdist.cpp -I/usr/include/opencascade $L -lTKSTEP -lTKXSBase -lTKShHealing -lTKSTEPBase -lTKSTEPAttr -lTKSTEP209 -o pcdist || exit 1
g++ -w -O1 -std=c++17 reproj.cpp -I/usr/include/opencascade $L -lTKSTEP -lTKXSBase -lTKShHealing -lTKSTEPBase -lTKSTEPAttr -lTKSTEP209 -o reproj || exit 1
g++ -w -O1 -std=c++17 fixvol.cpp -I/usr/include/opencascade $L -lTKSTEP -lTKXSBase -lTKShHealing -lTKSTEPBase -lTKSTEPAttr -lTKSTEP209 -o fixvol || exit 1
g++ -w -O1 -std=c++17 voidclass.cpp -I/usr/include/opencascade $L -o voidclass || exit 1
g++ -w -O1 -std=c++17 polewire.cpp -I/usr/include/opencascade $L -o polewire || exit 1
g++ -w -O1 -std=c++17 wirexing.cpp -I/usr/include/opencascade $L -lTKShHealing -o wirexing || exit 1
g++ -w -O1 -std=c++17 refspread.cpp -I/usr/include/opencascade $L -lTKSTEP -lTKXSBase -lTKShHealing -lTKSTEPBase -lTKSTEPAttr -lTKSTEP209 -o refspread || exit 1
g++ -w -O2 -std=c++17 shelljudge.cpp -I/usr/include/opencascade $L -o shelljudge || exit 1
g++ -w -O1 -std=c++17 bodydiff.cpp -I/usr/include/opencascade $L -lTKBO -lTKBool -lTKPrim -o bodydiff || exit 1
g++ -w -O1 -std=c++17 picks.cpp -I/usr/include/opencascade $L -o picks || exit 1

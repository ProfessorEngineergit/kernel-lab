#!/bin/sh
# Builds the native OCCT baseline runner against the system OCCT (Ubuntu: libocct-*-dev 7.6).
set -e
cd "$(dirname "$0")"
LIBS="-lTKernel -lTKMath -lTKG2d -lTKG3d -lTKGeomBase -lTKBRep -lTKGeomAlgo -lTKTopAlgo -lTKPrim -lTKBO -lTKBool -lTKFillet -lTKOffset -lTKFeat -lTKMesh -lTKShHealing -lTKSTEP -lTKSTEPBase -lTKSTEPAttr -lTKSTEP209 -lTKXSBase"
g++ -O2 -std=c++17 -I/usr/include/opencascade runner.cpp -o runner $LIBS

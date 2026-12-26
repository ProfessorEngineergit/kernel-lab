# turned, lofted and swept bodies edited further
S=/tmp/kl; . <(grep '^c()' $S/ring.sh); R=$S/bzk-run-$1; cd /opt/kernel-lab/bench; . $S/evd.sh
T="0 0 0 0 0 1 6.283185307179586 0"
# vase: foot 8, belly, neck 5, height 40
VA="revolve P 0 0 0 0 -1 0 1 0 0 1 4 l 0 0 8 0 s 4 8 0 18 10 2 25 6 40 l 6 40 0 40 l 0 40 0 0 $T"
# bottle of lines and arcs
BO="revolve P 0 0 0 0 -1 0 1 0 0 1 6 l 0 0 10 0 l 10 0 10 20 a 10 20 7.0710678118654755 27.071067811865476 4 30 l 4 30 4 40 l 4 40 0 40 l 0 40 0 0 $T"
# funnel square to circle, straight
R2="loft 1 2 P 0 0 0 0 0 1 1 0 0 1 4 l -10 -10 10 -10 l 10 -10 10 10 l 10 10 -10 10 l -10 10 -10 -10 P 0 0 20 0 0 1 1 0 0 1 4 a -4 -4 0 -5.656854249492381 4 -4 a 4 -4 5.656854249492381 0 4 4 a 4 4 0 5.656854249492381 -4 4 a -4 4 -5.656854249492381 0 -4 -4"
# loft through three rectangles
L3="loft 0 3 P 0 0 0 0 0 1 1 0 0 1 4 l -10 -10 10 -10 l 10 -10 10 10 l 10 10 -10 10 l -10 10 -10 -10 P 0 0 15 0 0 1 1 0 0 1 4 l -6 -6 6 -6 l 6 -6 6 6 l 6 6 -6 6 l -6 6 -6 -6 P 0 0 30 0 0 1 1 0 0 1 4 l -12 -8 12 -8 l 12 -8 12 8 l 12 8 -12 8 l -12 8 -12 -8"
# round pipe along a curve, square bar along it
WR="sweep P 0 0 0 0 0 1 1 0 0 1 2 a -3 0 0 3 3 0 a 3 0 0 -3 -3 0 P 0 0 0 0 -1 0 1 0 0 1 1 s 4 0 0 0 20 20 20 20 40"
WS="sweep P 0 0 0 0 0 1 1 0 0 1 4 l -3 -3 3 -3 l 3 -3 3 3 l 3 3 -3 3 l -3 3 -3 -3 P 0 0 0 0 -1 0 1 0 0 1 1 s 4 0 0 0 20 20 20 20 40"
# bar along line, arc, line
WL="sweep P 0 0 0 0 0 1 1 0 0 1 4 l -3 -3 3 -3 l 3 -3 3 3 l 3 3 -3 3 l -3 3 -3 -3 P 0 0 0 0 -1 0 1 0 0 1 3 l 0 0 0 20 a 0 20 2.9289321881345254 27.071067811865476 10 30 l 10 30 30 30"
all() { # name, body, height, top pick, bottom pick, rim pick top, rim pick bottom, side hole cylinder
n=$1; B=$2; H=$3
c "$n: open top 1" "$B\nshell 0 1 1 $4" -
c "$n: closed hollow" "$B\nshell 0 1 0" -
c "$n: open both" "$B\nshell 0 0.8 2 $4 $5" -
c "$n: fillet top rim .6" "$B\nfillet 0 0.6 1 $6" -
c "$n: chamfer bottom rim .6" "$B\nchamfer 0 0.6 1 $7" -
c "$n: fillet both then open top" "$B\nfillet 0 0.4 1 $6\nfillet 1 0.6 1 $7\nshell 2 0.3 1 $4" -
c "$n: side hole" "$B\n$8\ncut 0 1" -
c "$n: side hole, rim rounded" "$B\n$8\ncut 0 1\nfillet 2 0.3 1 $9" -
c "$n: handle fused" "$B\n$8\nfuse 0 1" -
c "$n: half cut away" "$B\nbox -50 0 -50 60 60 60\ncut 0 1" -
c "$n: shelled then hole" "$B\nshell 0 1 1 $4\n$8\ncut 1 2" -
c "$n: slot in the top" "$B\nbox -50 -0.7 $((H-4)) 60 0.7 60\ncut 0 1" -
}
for k in ${SETS:-VA BO R2 L3 WR WS WL}; do case $k in
VA) all VA "$VA" 40 "0 0 40" "0 0 0" "-6 0 40" "-8 0 0" "cylinder 0 0 14 1 0 0 1.5 30" "0 0 0";;
BO) all BO "$BO" 40 "0 0 40" "0 0 0" "-4 0 40" "-10 0 0" "cylinder 0 0 14 1 0 0 1.5 30" "10 0 15.5";;
R2) all R2 "$R2" 20 "0 0 20" "0 0 0" "5.656854249492381 0 20" "10 0 0" "cylinder 0 0 8 1 0 0 1.5 30" "0 0 0";;
L3) all L3 "$L3" 30 "0 0 30" "0 0 0" "12 0 30" "10 0 0" "cylinder 0 0 15 1 0 0 1.5 30" "6 0 16.5";;
WR) all WR "$WR" 40 "20 0 40" "0 0 0" "20 3 40" "0 3 0" "cylinder 10 0 20 0 1 0 1 30" "0 0 0";;
WS) all WS "$WS" 40 "20 0 40" "0 0 0" "20 3 40" "0 3 0" "cylinder 10 0 20 0 1 0 1 30" "10 3 21";;
WL) all WL "$WL" 30 "30 0 30" "0 0 0" "30 3 30" "0 3 0" "cylinder 20 0 30 0 1 0 1 30" "20 3 31";;
esac; done

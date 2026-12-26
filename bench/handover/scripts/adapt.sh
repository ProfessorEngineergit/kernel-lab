S=/tmp/kl; . <(grep '^c()' $S/ring.sh); R=$S/bzk-run-$1; cd /opt/kernel-lab/bench; . $S/evd.sh
q=5.656854249492381; r=4
BX="box -10 -10 -12 10 10 0"
LO="loft 1 2 P 0 0 0 0 0 1 1 0 0 1 4 l -10 -10 10 -10 l 10 -10 10 10 l 10 10 -10 10 l -10 10 -10 -10 P 0 0 20 0 0 1 1 0 0 1 1 c 0 0 $q"
CY="cylinder 0 0 20 0 0 1 $q 15"
F="$BX\n$LO\n$CY\nfuse 0 1\nfuse 3 2"
c "adapter fused" "$F" -
c "adapter hollow both" "$F\nshell 4 1 2 0 0 -12 0 0 35" -
c "adapter hollow top" "$F\nshell 4 1 1 0 0 35" -
c "adapter hollow bottom" "$F\nshell 4 1 1 0 0 -12" -
c "hollow, bolt holes" "$F\nshell 4 1 2 0 0 -12 0 0 35\ncylinder 0 0 -6 1 0 0 1.5 30\ncut 5 6" -
c "flange, holes" "$F\nshell 4 1 2 0 0 -12 0 0 35\nbox -16 -16 -12 16 16 -9\nbox -9 -9 -20 9 9 0\ncut 6 7\nfuse 5 8" -
c "vertical edges rounded" "$F\nfillet 4 1.5 4 10 10 -6 -10 10 -6 10 -10 -6 -10 -10 -6" -
c "vertical edges rounded, hollow" "$F\nfillet 4 1.5 4 10 10 -6 -10 10 -6 10 -10 -6 -10 -10 -6\nshell 5 1 2 0 0 -12 0 0 35" -
c "joint at the pipe rounded" "$F\nfillet 4 2 1 $q 0 20" -
c "joint at the pipe rounded, hollow" "$F\nfillet 4 2 1 $q 0 20\nshell 5 1 2 0 0 -12 0 0 35" -
c "pipe rim chamfer" "$F\nshell 4 1 2 0 0 -12 0 0 35\nchamfer 5 0.3 1 $q 0 35" -
c "duct hollow, fused pipe" "$LO\nshell 0 1 2 0 0 0 0 0 20\n$CY\ncylinder 0 0 19 0 0 1 4.656854249492381 20\ncut 2 3\nfuse 1 4" -
c "round to round hollow" "loft 1 2 P 0 0 0 0 0 1 1 0 0 1 1 c 0 0 12 P 0 0 25 0 0 1 1 0 0 1 1 c 6 0 7\nshell 0 1 2 0 0 0 6 0 25" -
c "ellipse to round hollow" "loft 1 2 P 0 0 0 0 0 1 1 0 0 1 1 e 0 0 15 0 8 0 6.283185307179586 1 P 0 0 25 0 0 1 1 0 0 1 1 c 0 0 7\nshell 0 1 2 0 0 0 0 0 25" -
c "smooth square, round, square" "loft 0 3 P 0 0 0 0 0 1 1 0 0 1 4 l -10 -10 10 -10 l 10 -10 10 10 l 10 10 -10 10 l -10 10 -10 -10 P 0 0 15 0 0 1 1 0 0 1 1 c 0 0 7 P 0 0 30 0 0 1 1 0 0 1 4 l -10 -10 10 -10 l 10 -10 10 10 l 10 10 -10 10 l -10 10 -10 -10\nshell 0 1 2 0 0 0 0 0 30" -

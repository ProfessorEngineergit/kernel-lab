S=/tmp/kl; . <(grep '^c()' $S/ring.sh); R=$S/bzk-run-$1; cd /opt/kernel-lab/bench; . $S/evd.sh
# Enclosure: rounded box, open, four screw posts with holes, lip, slots
V4="4 0 0 15 80 0 15 80 50 15 0 50 15"
EN="box 0 0 0 80 50 30\nfillet 0 6 $V4\nfillet 1 2 1 40 0 0\nshell 2 2 1 40 25 30"
c "enclosure" "$EN" -
PO="cylinder 9 9 1 0 0 1 3.5 25\ncylinder 71 9 1 0 0 1 3.5 25\ncylinder 71 41 1 0 0 1 3.5 25\ncylinder 9 41 1 0 0 1 3.5 25"
EP="$EN\n$PO\nfuse 3 4\nfuse 8 5\nfuse 9 6\nfuse 10 7"
c "posts" "$EP" -
c "posts, foot rounds" "$EP\nfillet 11 0.8 1 9 12.5 2" -
EH="$EP\ncylinder 9 9 6 0 0 1 1.2 25\ncylinder 71 9 6 0 0 1 1.2 25\ncylinder 71 41 6 0 0 1 1.2 25\ncylinder 9 41 6 0 0 1 1.2 25\ncutMany 11 4 12 13 14 15"
c "posts, holes" "$EH" -
c "posts, holes, chamfered" "$EH\nchamfer 16 0.4 1 10.2 9 26" -
c "lip" "$EH\nbox 1 1 28.5 79 49 31\nfillet 17 5 4 1 1 30 79 1 30 79 49 30 1 49 30\ncut 16 18" -
c "vents" "$EH\nbox 20 -1 10 22 3 22\nbox 26 -1 10 28 3 22\nbox 32 -1 10 34 3 22\nbox 38 -1 10 40 3 22\ncutMany 16 4 17 18 19 20" -
c "vents rounded" "$EH\nbox 20 -1 10 24 3 22\nfillet 17 1.9 4 20 1 10 24 1 10 20 1 22 24 1 22\ncut 16 18\nfillet 19 0.5 1 20 0 16" -
c "cable hole rounded" "$EH\ncylinder 85 25 14 -1 0 0 4 10\ncut 16 17\nfillet 18 0.7 1 80 29 14" -
c "wall drafted outside" "$EN\ndraft 3 0.03 0 0 1 0 0 0 1 0 25 15" -
# Lid
c "lid" "box 0 0 0 80 50 4\nfillet 0 6 4 0 0 2 80 0 2 80 50 2 0 50 2\nfillet 1 2 1 40 0 4\nbox 2.2 2.2 -3 77.8 47.8 1\nfillet 3 3.8 4 2.2 2.2 -1 77.8 2.2 -1 77.8 47.8 -1 2.2 47.8 -1\nfuse 2 4\nshell 5 1.5 1 40 25 -3" -
# L bracket with gusset, holes and rounds
LB="box 0 0 0 60 40 5\nbox 0 0 0 5 40 50\nfuse 0 1"
c "bracket inner round" "$LB\nfillet 2 6 1 5 20 5" -
c "bracket both rounds" "$LB\nfillet 2 6 1 5 20 5\nfillet 3 11 1 0 20 0" -
GU="extrude P 0 18 0 0 1 0 1 0 0 1 3 l 4 -4 4 -40 l 4 -40 45 -4 l 45 -4 4 -4 4 0"
c "bracket gusset" "$LB\n$GU\nfuse 2 3" -
c "gusset foot rounds" "$LB\n$GU\nfuse 2 3\nfillet 4 1.5 3 5 18 20 25 18 5 5 20 5" -
c "gusset all rounds" "$LB\n$GU\nfuse 2 3\nfillet 4 1.5 6 5 18 20 25 18 5 5 22 20 25 22 5 5 9 5 5 31 5" -
c "bracket holes, corner rounds" "$LB\nfillet 2 6 1 5 20 5\ncylinder 45 10 -1 0 0 1 3 8\ncylinder 45 30 -1 0 0 1 3 8\ncylinder -1 10 38 1 0 0 3 8\ncylinder -1 30 38 1 0 0 3 8\ncutMany 3 4 4 5 6 7\nfillet 8 8 4 60 0 2.5 60 40 2.5 2.5 0 50 2.5 40 50\nchamfer 9 0.8 1 48 10 5" -
# Knob: cylinder with finger dents, rounded top, bore with flat
KN="cylinder 0 0 0 0 0 1 20 15"
DN=""; N=8; ids=""; for k in $(seq 0 7); do DN="$DN\ncylinder $(python3 -c "import math;print(23*math.cos($k*math.pi/4),23*math.sin($k*math.pi/4))") -1 0 0 1 5 20"; ids="$ids $((k+1))"; done
KD="$KN$DN\ncutMany 0 8$ids"
c "knob dents" "$KD" -
c "knob dents, edges rounded" "$KD\nfillet 9 1 16 $(python3 -c "
import math
a=math.acos((23*23+20*20-25)/(2*23*20))
print(' '.join('%.9g %.9g 7.5'%(20*math.cos(k*math.pi/4+s*a),20*math.sin(k*math.pi/4+s*a)) for k in range(8) for s in (-1,1)))")" -
c "knob dents, edges and top" "$KD\nfillet 9 1 16 $(python3 -c "
import math
a=math.acos((23*23+20*20-25)/(2*23*20))
print(' '.join('%.9g %.9g 7.5'%(20*math.cos(k*math.pi/4+s*a),20*math.sin(k*math.pi/4+s*a)) for k in range(8) for s in (-1,1)))")\nfillet 10 1.5 1 18 0 15" -
c "knob dents, top" "$KD\nfillet 9 1.5 1 18 0 15" -
c "knob dents, hollow" "$KD\nshell 9 1.5 1 0 0 0" -
# Handle on a plate
HA="box -40 -10 0 40 10 5\nsweep P -25 0 3 0 0 1 1 0 0 1 1 c 0 0 4 P -25 0 0 0 -1 0 1 0 0 1 5 l 0 3 0 20 a 0 20 2.9289321881345245 27.071067811865476 10 30 l 10 30 40 30 a 40 30 47.071067811865476 27.071067811865476 50 20 l 50 20 50 3\nfuse 0 1"
c "handle" "$HA" -
c "handle foot rounds" "$HA\nfillet 2 2 2 -21 0 5 29 0 5" -
c "handle plate rounds" "$HA\nfillet 2 4 4 -40 -10 2.5 40 -10 2.5 40 10 2.5 -40 10 2.5\nfillet 3 1.5 1 0 -10 5" -

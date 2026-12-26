# turned bodies hollowed: status, volume along edges, OCCT
S=/tmp/kl; R=$S/bzk-run-$1; cd /opt/kernel-lab/bench
T="0 0 0 0 0 1 6.283185307179586 0"; H="revolve P 0 0 0 0 -1 0 1 0 0 1"
c() { printf "1 1e12 1 2\n$2\nshell 0 $3\n" > /dev/shm/tt.in; rm -f /dev/shm/tt.b /dev/shm/to.b
a=$(BZK_DEBUG_SHELL=1 BZK_APP=1 timeout 30 $R ../corpus /dev/shm/tt.b < /dev/shm/tt.in 2>&1 | grep -E "^turned|^ok|^unsup" | sed 's/unsupported //' | tail -3 | cut -c1-70 | tr '\n' '|'); o=$(timeout 20 occt-native/runner ../corpus /dev/shm/to.b < /dev/shm/tt.in 2>/dev/null | tail -1 | cut -c1-25)
e() { [ -e $1 ] && echo "$(timeout 15 tools/edgevol $1 | cut -d' ' -f1) $(tools/brepcheck $1 | head -1) f$(tools/shells $1 1 | grep -c '  face') s$(tools/shells $1 1 | grep -c '^ shell')"; }; echo "$1 | $a $(e /dev/shm/tt.b) || $o $(e /dev/shm/to.b)"; }
VA="$H 4 l 0 0 8 0 s 4 8 0 18 10 2 25 6 40 l 6 40 0 40 l 0 40 0 0 $T"
BO="$H 6 l 0 0 10 0 l 10 0 10 20 a 10 20 7.0710678118654755 27.071067811865476 4 30 l 4 30 4 40 l 4 40 0 40 l 0 40 0 0 $T"
BW="$H 4 a 0 0 7.071067811865475 2.9289321881345254 10 10 l 10 10 6 10 a 6 10 4.242640687119286 5.757359312880714 0 4 l 0 4 0 0 $T"
CO="$H 3 l 0 0 12 0 l 12 0 0 20 l 0 20 0 0 $T"
FU="$H 5 l 0 0 12 0 l 12 0 12 20 l 12 20 8 20 l 8 20 0 12 l 0 12 0 0 $T"
RI="$H 4 l 10 0 20 0 l 20 0 20 8 l 20 8 10 8 l 10 8 10 0 $T"
GR="$H 8 l 0 0 12 0 l 12 0 12 8 l 12 8 9 8 l 9 8 9 14 l 9 14 12 14 l 12 14 12 24 l 12 24 0 24 l 0 24 0 0 $T"
TO="$H 2 a 14 0 10 4 6 0 a 6 0 10 -4 14 0 $T"
EL="$H 2 e 0 10 8 0 0.75 -1.5707963267948966 1.5707963267948966 0 l 0 16 0 4 $T"
c vase_top "$VA" "1 1 0 0 40"; c vase_foot "$VA" "1 1 0 0 0"; c vase_both ".." "1 0" >/dev/null; c vase_both "$VA" "0.8 2 0 0 40 0 0 0"; c vase_shut "$VA" "1 0"
c bottle "$BO" "1 1 0 0 40"; c bottle_foot "$BO" "1 1 0 0 0"; c bottle_both "$BO" "1.5 2 0 0 0 0 0 40"; c bottle_shut "$BO" "1 0"; c bottle_neck "$BO" "3.9 1 0 0 0"
c bowl_rim "$BW" "1 1 8 0 10"; c bowl_shut "$BW" "1 0"
c cone "$CO" "1 1 0 0 0"; c cone_shut "$CO" "1 0"; c funnel "$FU" "1 1 0 0 0"; c funnel_shut "$FU" "1 0"; c funnel_side "$FU" "1 1 12 0 5"
c ring_top "$RI" "1 1 15 0 8"; c ring_in "$RI" "1 1 10 0 4"; c ring_shut "$RI" "1 0"; c groove "$GR" "1 1 0 0 24"; c groove_foot "$GR" "1 1 0 0 0"; c groove_shut "$GR" "1 0"; c groove_thick "$GR" "3 1 0 0 24"
c torus_shut "$TO" "1 0"; c ell_shut "$EL" "1 0"
# opened beside a round, and rounds elsewhere
RT="$H 5 l 0 0 12 0 l 12 0 12 18 a 12 18 11.414213562373096 19.414213562373096 10 20 l 10 20 0 20 l 0 20 0 0 $T"
RV="$H 5 l 0 0 6 0 a 6 0 7.414213562373095 0.5857864376269049 8 2 s 4 8 2 18 12 2 25 6 40 l 6 40 0 40 l 0 40 0 0 $T"
IN="$H 7 l 0 0 12 0 l 12 0 12 8 a 12 8 11.414213562373096 9.414213562373096 10 10 l 10 10 8 10 a 8 10 6.585786437626905 10.585786437626904 6 12 l 6 12 6 24 l 6 24 0 24 $T"
EC="$H 4 l 0 0 9 0 e 0 0 9 5 0 0 1.2 0 l 3.2612197 4.6601954 0 4.6601954 l 0 4.6601954 0 0 $T"
IN=$(echo "$IN" | sed 's/ 7 l 0 0 12 0/ 8 l 0 0 12 0/; s/l 6 24 0 24/l 6 24 0 24 l 0 24 0 0/')
c round_t1 "$RT" "1 1 0 0 20"; c round_t3 "$RT" "3 1 0 0 20"; c round_foot "$RT" "1 1 0 0 0"; c round_foot3 "$RT" "3 1 0 0 0"; c round_shut "$RT" "1 0"
c rvase_foot "$RV" "1 1 0 0 0"; c rvase_top "$RV" "1 1 0 0 40"; c rvase_both "$RV" "1 2 0 0 0 0 0 40"
c in_top "$IN" "1 1 0 0 24"; c in_foot "$IN" "1 1 0 0 0"; c in_foot2.5 "$IN" "2.5 1 0 0 0"; c in_foot3.5 "$IN" "3.5 1 0 0 0"

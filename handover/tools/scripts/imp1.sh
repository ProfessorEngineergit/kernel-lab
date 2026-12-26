S=/tmp/kl; cd /opt/kernel-lab/bench; id=$1; n=${id/\//_}
printf '1 1e12 0 1\nimport %s.step\n' $id > /dev/shm/i-$n.in
$S/bzk-run-cur ../corpus /dev/shm/iu-$n.b < /dev/shm/i-$n.in >/dev/null 2>&1; occt-native/runner ../corpus /dev/shm/io-$n.b < /dev/shm/i-$n.in > /dev/null 2>&1
e(){ timeout 50 tools/edgevol $1 | cut -d' ' -f1; }; t(){ timeout 50 tools/tightvol $1 | cut -d' ' -f1; }
echo "$id us $(e /dev/shm/iu-$n.b) $(t /dev/shm/iu-$n.b) occt $(e /dev/shm/io-$n.b) $(t /dev/shm/io-$n.b)"

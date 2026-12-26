# reg_f.sh <old> <new> <list> <jobs>
S=/tmp/kl; cd /opt/kernel-lab/bench; rm -f $S/samef$2.*
xargs -a $3 -P ${4:-3} -n 1 python3 $S/same.py $1 $2 > $S/samef$2.txt 2>/dev/null; touch $S/samef$2.done

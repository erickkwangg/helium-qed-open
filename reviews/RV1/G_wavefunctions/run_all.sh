#!/bin/sh
# RV1 area G: commands that produced the *_output.txt files in this directory (run from this directory).
# Each step takes seconds to about a minute on one core. Wave-function files go to /tmp.
set -e
(echo "# indep_hyl.py, helium 2^3S, single Hylleraas exponent pair (2, 17/20), reviewer's own code"
 for om in 4 5 6 7 8 9 10 11; do python3 indep_hyl.py $om 2 1 17 20 /tmp/rvG_wfB_om$om.json | python3 -c "
import json,sys
r=json.load(sys.stdin)
print('omega=%d N=%d a=%s b=%s E=%s virial=%s Q53=%s Q7=%s Q1=%s Q3=%s Q52=%s'%(r['omega'],r['N'],r['a'],r['b'],r['E'],r['virial_minus_V_over_2T'],r['Q53_<1/r1>'],r['Q7_<1/r12>'],r['Q1'],r['Q3'],r['Q52']))"; done) > indep_hyl_output.txt
(for run in "6 40 40 24 geo" "6 40 40 24 lin" "8 56 56 32 geo" "8 72 72 40 geo" "8 56 56 32 lin" "10 64 64 32 geo"; do set -- $run
   python3 indep_q63.py /tmp/rvG_wfB_om$1.json $2 $3 $4 $5; done) > indep_q63_output.txt
python3 indep_q57.py /tmp/rvG_wfB_om4.json /tmp/rvG_wfB_om5.json /tmp/rvG_wfB_om6.json /tmp/rvG_wfB_om7.json \
   /tmp/rvG_wfB_om8.json /tmp/rvG_wfB_om9.json /tmp/rvG_wfB_om10.json /tmp/rvG_wfB_om11.json > indep_q57_output.txt
python3 assemble_check.py > assemble_check_output.txt
python3 uncertainty_check.py > uncertainty_check_output.txt
python3 check_integral_621_642.py > check_integral_621_642_output.txt
python3 r1_independent_check.py > r1_independent_check_output.txt

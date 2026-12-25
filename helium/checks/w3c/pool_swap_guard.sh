#!/bin/bash
# W3c run 47: an operational aid for he_el2p_rows.py's forked pool on the GitHub runner (16 GB). Not part of any rule; it
# only sends stop and continue signals, which change no computed number (each row is one deterministic job).
#
# The half basis at omega_Phi 6 leaves a parent of about 8.5 GB, and each pool worker needs 3.2 to 3.5 GB of its own, so
# three workers need more than the runner's memory (run 47, NOTES.md section 61). With extra swap for the parent's cold
# pages, three workers run at full speed. This guard stops the newest running worker if swap still runs short (free
# below 1000 MB), and continues it when the other workers have been idle for 10 s (only stopped workers' tasks are left)
# or swap is back above 3000 MB. Never kill a pool worker instead: a task in flight is lost and pool.map waits forever.
#
# Use (run 47's recipe; the extra swap file lives only on the throwaway runner):
#   sudo fallocate -l 6G /swapfile_w3c && sudo chmod 600 /swapfile_w3c && sudo mkswap /swapfile_w3c && sudo swapon /swapfile_w3c
#   OMP_NUM_THREADS=1 setsid nohup python helium/checks/w3c/he_el2p_rows.py 6 half 3 P1 > /tmp/half_P1.log 2>&1 &
#   bash helium/checks/w3c/pool_swap_guard.sh <PID of that python process> /tmp/pool_guard.log &
MAIN=$1; LOG=${2:-/tmp/pool_guard.log}; stopped=""
ticks() { t=0; for p in $(pgrep -P $MAIN | grep -v "^$1$"); do t=$((t + $(awk '{print $14 + $15}' /proc/$p/stat 2>/dev/null || echo 0))); done; echo $t; }
while kill -0 $MAIN 2>/dev/null; do
  sw=$(awk '/SwapFree/ {print int($2/1024)}' /proc/meminfo)
  if [ -z "$stopped" ] && [ $sw -lt 1000 ] && [ $(pgrep -P $MAIN | wc -l) -ge 2 ]; then
    stopped=$(pgrep -P $MAIN | sort -n | tail -1); kill -STOP $stopped
    echo "$(date -u +%T) stop worker $stopped (swap free $sw MB)" >> $LOG
  elif [ -n "$stopped" ]; then
    t1=$(ticks $stopped); sleep 10; t2=$(ticks $stopped); sw=$(awk '/SwapFree/ {print int($2/1024)}' /proc/meminfo)
    if [ $sw -gt 3000 ] || [ $((t2 - t1)) -lt 50 ]; then
      kill -CONT $stopped; echo "$(date -u +%T) continue worker $stopped (swap free $sw MB)" >> $LOG; stopped=""; sleep 30
    fi
  fi
  sleep 1
done
[ -n "$stopped" ] && kill -CONT $stopped
echo "$(date -u +%T) job ended" >> $LOG

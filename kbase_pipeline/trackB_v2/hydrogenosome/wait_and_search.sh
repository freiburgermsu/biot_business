#!/bin/bash
# Waits until other blastp/diamond processes of this user leave room under the 64-thread cap, then runs run_search.sh with T threads.
T=${T:-32}
while true; do
  n=$(pgrep -u "$(id -u)" -x blastp | wc -l); m=$(pgrep -u "$(id -u)" -x diamond | wc -l)
  if [ $((n + m)) -le $((64 - T)) ]; then break; fi
  echo "$(date -Is) waiting: $n blastp + $m diamond running"; sleep 60
done
echo "$(date -Is) starting with T=$T"
T=$T exec "$(dirname "$0")/run_search.sh"

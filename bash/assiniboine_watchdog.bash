#!/bin/bash
# Print a line for each external tool process in an assiniboine run whose CPU
# time has not increased over the last 10 minutes (possible hang). Run from bash/.
declare -A last
while true; do
	for pid in $(pgrep -f "assiniboine/.*_output" ); do
		comm=$(ps -o comm= -p $pid 2>/dev/null) || continue
		case $comm in muscle5|usearch|hmmsearch|hmmbuild|hmmalign|jackhmmer|diamond|blastp|makeblastdb|mcl) ;; *) continue ;; esac
		t=$(awk '{print $14+$15}' /proc/$pid/stat 2>/dev/null) || continue
		if [ -n "${last[$pid]:-}" ] && [ "${last[$pid]}" = "$t" ]; then
			echo "$(date '+%F %T') possible hang: pid $pid $comm $(ps -o args= -p $pid | cut -c1-150)"
		fi
		last[$pid]=$t
	done
	sleep 600
done

#!/bin/bash
# Usage: launch.sh <scriptname-without-.m>   (runs paper_runs/<script>.m detached, keeps the Mac awake)
cd "$(dirname "$0")" && mkdir -p logs
nohup caffeinate -ims /Applications/MATLAB_R2025b.app/bin/matlab -batch "try, run('$1.m'); catch e, disp(getReport(e)); end" > "logs/$1.log" 2>&1 &
echo $! > "logs/$1.pid"
echo "launched $1 pid $(cat logs/$1.pid)"

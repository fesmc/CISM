#!/bin/bash
# Tests of the host-model interface cism_api against cism_driver, on the dome test (DIVA):
#  1. api  == driver: initial fields given in memory instead of the [CF input] file, CISM's
#     output written after each cism_run; every output variable bit for bit.
#  2. boundary conditions: the same run setting the forcing and the bed from the input
#     fields before each step (cism_set_forcing, cism_set_bed); bit for bit as 1, and
#     the mass budget printed from cism_get_state and cism_get_fluxes.
#  3. restart: run to t = 5 yr, cism_write_restart, continue from it with cism_init
#     (restart_file) to 10 yr; every time slice bit for bit against the driver's.
#  4. restart in the same process: at 5 yr, cism_write_restart, cism_end and cism_init
#     (restart_file), then on to 10 yr; bit for bit against the driver.
#
#   tests/cism_api/run_tests.sh <build dir> [work dir]
#
# Needs python3 with numpy and netCDF4. MPI launcher: $LAUNCH (default: srun -n 1).
set -u
B=$(readlink -f "$1")
W=${2:-$PWD/cism_api_tests}
T=$(dirname "$(readlink -f "$0")")
DOME=$T/../dome
LAUNCH=${LAUNCH:-srun -n 1}
DRIVER=$B/cism_driver/cism_driver
API=$B/cism_api/test/cism_api_test

rm -rf "$W" && mkdir -p "$W" && cd "$W" || exit 1
cp "$DOME"/runDome.py "$DOME"/netCDF.py "$DOME"/dome.config.diva .
python3 runDome.py -c dome.config.diva -s -o setup > /dev/null || { echo "dome setup failed"; exit 1; }
cp setup/dome.0031.nc input.nc

# config variants: the output file name; without [CF input] for the API
python3 - <<'PY'
import re
src = open("setup/dome.0031.config").read()
def variant(out, drop_input):
    s = re.sub(r"(?m)^name\s*=\s*\S*\.out\.nc", f"name = {out}", src)
    s = s.replace("dome.0031.nc", "input.nc")
    if drop_input:
        s = re.sub(r"(?ms)^\[CF input\].*?(?=^\[|\Z)", "", s)
    return s
open("driver.config", "w").write(variant("driver.out.nc", False))
open("api.config", "w").write(variant("api.out.nc", True))
open("apibc.config", "w").write(variant("apibc.out.nc", True))
open("part1.config", "w").write(variant("part1.out.nc", True))
open("part2.config", "w").write(variant("part2.out.nc", True))
open("reinit.config", "w").write(variant("reinit.out.nc", True))
PY

rc=0
$LAUNCH "$DRIVER" driver.config > driver.log 2>&1 || { echo "driver run failed"; rc=1; }
$LAUNCH "$API" run api.config input.nc 10 > api.log 2>&1 || { echo "api run failed"; rc=1; }
echo "== 1. api vs driver"
python3 "$T"/nccmp.py driver.out.nc api.out.nc || rc=1

$LAUNCH "$API" runbc apibc.config input.nc 10 > apibc.log 2>&1 || { echo "api runbc failed"; rc=1; }
echo "== 2. api setting the forcing and the bed every step vs driver"
python3 "$T"/nccmp.py driver.out.nc apibc.out.nc || rc=1
grep " budget" apibc.log | tail -3

$LAUNCH "$API" run part1.config input.nc 5 restart5.nc > part1.log 2>&1 || { echo "api part 1 failed"; rc=1; }
$LAUNCH "$API" cont part2.config restart5.nc 10 > part2.log 2>&1 || { echo "api part 2 failed"; rc=1; }
echo "== 3. restart at 5 yr, continued to 10 yr, vs driver"
python3 "$T"/nccmp.py driver.out.nc part2.out.nc --by-time || rc=1

$LAUNCH "$API" reinit reinit.config input.nc 10 restart5r.nc 5 > reinit.log 2>&1 || { echo "api reinit failed"; rc=1; }
echo "== 4. restart at 5 yr in the same process, continued to 10 yr, vs driver"
python3 "$T"/nccmp.py driver.out.nc reinit.out.nc --by-time || rc=1

[ $rc = 0 ] && echo "cism_api tests: PASS" || echo "cism_api tests: FAIL"
exit $rc

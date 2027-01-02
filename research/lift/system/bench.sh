# bash research/lift/system/bench.sh TREE LABEL   all four reference sets; MESH=uniform keeps the start mesh
T=$(realpath "$1"); L=$2; mkdir -p "${OUT:-../one-system-out}"; O=$(realpath "${OUT:-../one-system-out}"); PY="$PWD/.venv/bin/python -B"; export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
cd research/lift
$PY all33.py $T $O/all33_$L | grep -v " s $"; $PY all33.py table $O/all33_$L > $O/all33_$L.txt
$PY own.py 1,2,5,6,7,8 $T > $O/own_$L.txt 2>&1
$PY pins_apart.py $T > $O/pins_$L.txt 2>&1
cd complex; $PY prog3.py $T $O/refs3_$L | grep -v " s$"; $PY prog3.py table $O/refs3_$L | sed "s#$O/refs3_##" > $O/refs3_$L.txt

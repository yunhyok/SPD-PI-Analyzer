# bash research/lift/system/whole.sh TREE LABEL BOARD..: whole runs as the program does them, one after the other (593 points, 1 kHz to 2 GHz, 4 threads)
T=$1; L=$2; shift 2; O=${OUT:-../one-system-out}/whole; mkdir -p $O; export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for b in "$@"; do n=$(basename $b .spd); timeout ${LIMIT:-3000} .venv/bin/python -B -W ignore research/lift/system/run.py $T $b 2 adaptive 593 4 $O/${n}_$L.npz > $O/${n}_$L.txt 2>&1; echo "$n $L exit $?"; done

#!/bin/bash
# Second round: the trees whose defaults carry the variant (no --set, because a constant set in the
# calling process does not reach worker processes that are spawned, as on Windows), on the built-in
# example and on the eight synthetic boards (research/ref25d/boards/a..g.spd, research/main/boards/b0.spd).
# Each wt-NAME is a worktree of v0.4.0 with one patch applied:
#   g0 f d     research/multilayer/patches/variant_{g0,f,d}.diff
#   g05 mass055 pat04   research/main/patches/{g05,mass055,pat04}.diff
#   el         research/element/patches/variant.diff       (switches at their defaults)
#   m          research/contacts/patches/variant_m.diff
#   l8         research/adaptive/patches/limit8.diff
set -u
REPO=<repo>
PY=$REPO/.venv/bin/python
AB=<scratch>/ab
cd $REPO
export QT_QPA_PLATFORM=offscreen
run() { # name tree boards extra...
  local name=$1 tree=$2 boards=$3; shift 3
  local t0=$SECONDS; $PY tests/real_boards.py solve $boards $AB/out/$name --tree $tree --mesh adaptive "$@" 2>&1 | tail -1; echo "$name wall $((SECONDS-t0)) s"
}
for n in g05 mass055 pat04 el; do run t-$n $AB/wt-$n $AB/boards --points 41; done
run syn-adaptive $REPO $AB/syn --workers 1
for n in g0 g05 f d m l8 el mass055 pat04; do run syn-$n $AB/wt-$n $AB/syn --workers 1; done
show() { echo "== $1 -> $2"; $PY tests/real_boards.py differ $3 $AB/out/$1 $AB/out/$2 | tail -${4:-1}; }
show g05 t-g05 $AB/boards
show el-mass055 t-mass055 $AB/boards
show adaptive t-el $AB/boards
show adaptive t-mass055 $AB/boards
show adaptive t-pat04 $AB/boards
for n in g0 g05 f d m l8 el mass055 pat04; do show syn-adaptive syn-$n $AB/syn 10; done

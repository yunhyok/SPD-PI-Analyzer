#!/bin/bash
# A/B flow exactly as the document will describe it: worktree of the release, apply one patch, solve with --tree, differ.
set -u
REPO=<repo>
PY=$REPO/.venv/bin/python
AB=<scratch>/ab
cd $REPO
export QT_QPA_PLATFORM=offscreen
run() { # name tree extra...
  local name=$1 tree=$2; shift 2
  local t0=$SECONDS; $PY tests/real_boards.py solve $AB/boards $AB/out/$name --tree $tree --mesh adaptive --points 41 "$@" 2>&1 | tail -2; echo "$name wall $((SECONDS-t0)) s"
}
run adaptive $REPO
for item in "g0 research/multilayer/patches/variant_g0.diff" "f research/multilayer/patches/variant_f.diff" "d research/multilayer/patches/variant_d.diff" "m research/contacts/patches/variant_m.diff" "l8 $AB/patches/limit8.diff" "el research/element/patches/variant.diff" "holes research/holes/patches/variant.diff"; do
  set -- $item
  wt=$AB/wt-$1
  [ -d $wt ] && continue
  git worktree add --detach $wt HEAD >/dev/null 2>&1
  case $2 in /*) p=$2;; *) p=$REPO/$2;; esac
  git -C $wt apply $p && echo "applied $1" || echo "APPLY FAILED $1"
done
run g0 $AB/wt-g0
run g0-off $AB/wt-g0 --set mesh.GND_SCALE=1
run f $AB/wt-f
run d $AB/wt-d
run m $AB/wt-m
run m-off $AB/wt-m --set mesh.MERGE=0
run l8 $AB/wt-l8
run el-off $AB/wt-el
run el-mass055 $AB/wt-el --set mesh.MASS=0.55
run el-modes20 $AB/wt-el --set fields.MODE_LIMIT=20
run holes-off $AB/wt-holes
for n in g0 g0-off f d m m-off l8 el-off el-mass055 el-modes20 holes-off; do
  echo "== adaptive -> $n"; $PY tests/real_boards.py differ $AB/boards $AB/out/adaptive $AB/out/$n | tail -1
done

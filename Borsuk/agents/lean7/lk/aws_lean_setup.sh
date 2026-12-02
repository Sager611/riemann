#!/bin/bash
# lean7: install Lean (elan, toolchain v4.35.0-rc2) and Mathlib (cache) on the AWS box, project ~/l7lean.
# Run on the box via: bash Borsuk/.scratch/aws_run.sh lean7 leansetup 'bash Borsuk/agents/lean7/lk/aws_lean_setup.sh'
set -ex
LK=$HOME/riemann/Borsuk/agents/lean7/lk
if [ ! -x $HOME/.elan/bin/lake ]; then
  curl -sSfL https://raw.githubusercontent.com/leanprover/elan/master/elan-init.sh -o /tmp/elan-init.sh
  bash /tmp/elan-init.sh -y --default-toolchain leanprover/lean4:v4.35.0-rc2 --no-modify-path
fi
export PATH=$HOME/.elan/bin:$PATH
mkdir -p $HOME/l7lean/mods
cd $HOME/l7lean
cp $LK/lakefile.toml $LK/lean-toolchain $LK/lake-manifest.json .
mkdir -p Riemann && echo 'import Mathlib.Tactic.Ring' > Riemann.lean
lake exe cache get
printf 'import Mathlib.Analysis.InnerProductSpace.PiL2\nexample : (2:ℚ) + 2 = 4 := by norm_num\n' > /tmp/l7t.lean
time lake env lean /tmp/l7t.lean
du -sh $HOME/l7lean/.lake
echo SETUP_OK


#!/bin/bash
# lean7: clean from-source rebuild of all modules in ~/l7lean/clean (make -j 11), logs to Borsuk/agents/lean7/aws/clean/.
export PATH=$HOME/.elan/bin:$PATH
LK=$HOME/riemann/Borsuk/agents/lean7/lk
OUT=$HOME/riemann/Borsuk/agents/lean7/aws/clean
rm -rf $HOME/l7lean/clean
mkdir -p $HOME/l7lean/clean/mods $HOME/l7lean/clean/logs $OUT
cp $LK/mods/*.lean $HOME/l7lean/clean/mods/
cp $LK/mods/Makefile.clean $HOME/l7lean/clean/Makefile
ln -sfn $LK/mods/data $HOME/l7lean/clean/mods/data
cd $HOME/l7lean/clean
start=$(date +%s)
make -k -j 11 all > $HOME/l7lean/clean/logs/make.out 2>&1
echo "make rc=$? seconds=$(( $(date +%s) - start )) $(date -u +%FT%TZ)" >> $HOME/l7lean/clean/logs/BUILD.txt
cp $HOME/l7lean/clean/logs/BUILD.txt $HOME/l7lean/clean/logs/make.out $OUT/
for m in L7DRFinal L7Final L7DRObl L7DRSound L7CovSound L7Delta L7Pow L7T4; do cp $HOME/l7lean/clean/logs/$m.log $OUT/ 2>/dev/null; done
awk '/error/ {print FILENAME; nextfile}' $HOME/l7lean/clean/logs/*.log > $OUT/errors.txt

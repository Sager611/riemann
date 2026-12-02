"""Timing probes for the Lean checker."""
import sys
import pathlib
d = pathlib.Path(__file__).parent
cert = (d / sys.argv[1]).read_text().splitlines()
data = ' '.join(cert[1:])
head = '''import Mathlib.Data.Rat.Floor
import Mathlib.Data.Fin.Tuple.Basic
import Mathlib.Algebra.BigOperators.Fin
import Mathlib.Algebra.Order.Floor.Ring
'''
body = (d / 'check_defs.txt').read_text()
test = '''
namespace P7
def certData : String := "%s"

def countLeaves : CTree → Nat
  | .leaf _ => 1
  | .node _ l r => countLeaves l + countLeaves r

def firstLeaf : CTree → Mult
  | .leaf m => m
  | .node _ l _ => firstLeaf l

set_option profiler true
def leafs : CTree → List Mult
  | .leaf m => [m]
  | .node _ l r => leafs l ++ leafs r
#eval (leafs (certTrees certData 0)).length
#eval treeOK (215/871) (1/2^24) 0 true (fun _ => 0) (fun _ => 1) (certTrees certData 0)
end P7
''' % data
(d / 'P7Probe.lean').write_text(head + body + test)
print('ok')

"""Write P7CheckTest.lean: checker defs (check_defs.txt) + certificate data string + native_decide run."""
import sys
import pathlib
d = pathlib.Path(__file__).parent
cert = (d / sys.argv[1]).read_text().splitlines()
assert cert[0].startswith('P7CERT')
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

#eval (certTrees certData 0 |> fun t => match t with | .leaf _ => "leaf" | .node _ _ _ => "node")
#eval certOK (215/871) (1/2^24) (certTrees certData)

theorem cert_ok : certOK (215/871) (1/2^24) (certTrees certData) = true := by native_decide
end P7
#print axioms P7.cert_ok
''' % data
(d / 'P7CheckTest.lean').write_text(head + body + test)
print('wrote', len(data), 'chars of data')

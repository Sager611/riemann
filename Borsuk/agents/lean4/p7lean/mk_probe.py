"""Timing probe: header + checker defs + data; evaluates facet 0 and the full check with the profiler."""
import sys
import pathlib
d = pathlib.Path(__file__).parent
cert = (d / sys.argv[1]).read_text().splitlines()
data = ' '.join(cert[1:])
what = sys.argv[2] if len(sys.argv) > 2 else 'facet0'
test = '''
namespace P7Chk
def certData : String := "%s"
set_option profiler true
#eval (certTreesL certData).length
''' % data
if what == 'facet0':
    test += '#eval treeOK (vertArr (215/871)) (1/2^24) (mkFacet 0 true) ⟨0, 0, 0⟩ ⟨1, 1, 1⟩ (certTrees certData 0)\n'
else:
    test += '#eval certOK (215/871) (1/2^24) (certTrees certData)\ntheorem cert_ok : certOK (215/871) (1/2^24) (certTrees certData) = true := by native_decide\n'
    test += 'end P7Chk\n#print axioms P7Chk.cert_ok\nnamespace P7Chk\n'
test += 'end P7Chk\n'
(d / 'P7Probe.lean').write_text((d / 'header.txt').read_text() + (d / 'check_defs.txt').read_text() + test)
print('ok')

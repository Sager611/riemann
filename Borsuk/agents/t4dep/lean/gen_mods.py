"""gen_mods.py (agent t4dep): build inputs for the Lean proof of T4Rule (365/1000) on the remote box (or locally).
For each cone c00..c29: convert the t4pd certificate (Lean-semantics build, T4PD_CERT) with lean_cert.py into
OUT/data/T4P_cXX.txt and write the module OUT/T4PC_XX.lean (include_str + native_decide of coneOK for the cone's chain).
Also copies T4PRed.lean, T4PChk.lean, T4PAsm.lean, T4PFinal.lean to OUT and writes OUT/DATA_SHA256.txt.
Usage: python3 gen_mods.py BANDDIR CERTDIR OUT    (BANDDIR has cXX.in, CERTDIR has band0365_cXX.cert)"""
import hashlib
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))


def main():
    band, certs, out = sys.argv[1:4]
    os.makedirs(os.path.join(out, 'data'), exist_ok=True)
    for m in ('T4PRed', 'T4PChk', 'T4PAsm', 'T4PFinal'):
        open(os.path.join(out, m + '.lean'), 'w').write(open(os.path.join(HERE, m + '.lean')).read())
    sha = []
    for c in range(int(os.environ.get('NCONES', '30'))):
        tag = 'c%02d' % c
        dat = os.path.join(out, 'data', 'T4P_%s.txt' % tag)
        r = subprocess.run([sys.executable, os.path.join(HERE, 'lean_cert.py'), os.path.join(band, tag + '.in'),
                            os.path.join(certs, 'band0365_%s.cert' % tag), dat], capture_output=True, text=True, check=True)
        chain = eval(r.stdout.split('chain ')[1].split(' leaves')[0])
        rank = [chain.index(e) for e in range(6)]
        open(os.path.join(out, 'T4PC_%02d.lean' % c), 'w').write(
            'import T4PChk\n\nnamespace T4P\n\n'
            'def dat_%02d : String := include_str "data/T4P_%s.txt"\n\n' % (c, tag) +
            '/-- t4dep cone %s (chain %s): the certificate passes the checker. -/\n' % (tag, chain) +
            'theorem cone_ok_%02d : coneOK ![%s] ![%s] ((parseCone dat_%02d).getD coneZero) = true := by\n'
            '  native_decide\n\nend T4P\n' % (c, ', '.join(map(str, chain)), ', '.join(map(str, rank)), c))
        h = hashlib.sha256(open(dat, 'rb').read()).hexdigest()
        sha.append('T4P_%s.txt sha256 %s chain %s %s' % (tag, h, chain, r.stdout.strip().split('leaves ')[1] + ' leaves'))
        print(sha[-1], flush=True)
    open(os.path.join(out, 'DATA_SHA256.txt'), 'w').write('\n'.join(sha) + '\n')


if __name__ == '__main__':
    main()

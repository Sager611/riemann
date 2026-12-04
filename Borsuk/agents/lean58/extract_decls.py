#!/usr/bin/env python3
"""lean58: extract docstrings + statements (no proofs) of selected declarations for reviewer packages.
Usage: extract_decls.py FILE NAME [NAME ...]"""
import sys, re
src = open(sys.argv[1]).read().split('\n')
names = set(sys.argv[2:])
out = []
i = 0
while i < len(src):
    line = src[i]
    m = re.match(r'^(noncomputable def|def|theorem|structure|abbrev)\s+([\w.]+)', line)
    if m and (m.group(2) in names or m.group(2).split('.')[-1] in names):
        # docstring above
        j = i - 1
        doc = []
        if j >= 0 and src[j].rstrip().endswith('-/'):
            while j >= 0:
                doc.insert(0, src[j])
                if src[j].lstrip().startswith('/--'): break
                j -= 1
        block = [line]
        if m.group(1) == 'structure':
            k = i + 1
            while k < len(src) and src[k].strip() != '':
                block.append(src[k]); k += 1
        else:
            k = i
            while k < len(src) and ':=' not in src[k]:
                k += 1
                if k < len(src): block.append(src[k])
            # cut proof part
            last = block[-1]
            if ':= by' in last: block[-1] = last[:last.index(':= by')] + ':= by ...'
            elif ':=' in last and m.group(1) == 'theorem': block[-1] = last[:last.index(':=')] + ':= ...'
            else:
                # def: include body until blank line
                k2 = k + 1
                while k2 < len(src) and src[k2].strip() != '' and not re.match(r'^(theorem|def|noncomputable|structure|/--|/-!)', src[k2]):
                    block.append(src[k2]); k2 += 1
        out.append('\n'.join(doc + block))
    i += 1
print('\n\n'.join(out))


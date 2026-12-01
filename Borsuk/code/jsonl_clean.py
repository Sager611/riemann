#!/usr/bin/env python3
"""Drop unparsable (partial) lines from the given JSONL files (results restored from a sync taken mid-write)."""
import sys, json
for fn in sys.argv[1:]:
    try: lines = open(fn).read().split(chr(10))
    except FileNotFoundError: continue
    ok = []
    for l in lines:
        if not l.strip(): continue
        try: json.loads(l); ok.append(l)
        except Exception: pass
    open(fn, 'w').write(chr(10).join(ok) + (chr(10) if ok else ''))

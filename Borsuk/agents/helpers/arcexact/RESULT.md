# Exact E5 row hybrids

**Certified:** None of the 1,860 non-original row hybrids from the 17 supplied samples admits offsets at any phase in frame (++). All 24 within-sample pairs of original schedules have disjoint phase loci. No sample mixing.

- [check.py](check.py) reads [multi.tsv](../../borsukdirect4/multi.tsv), [blocks.tsv](../../borsukdirect4/blocks.tsv) and the first row of [family.tsv](../../borsukarc4/family.tsv). It exhausts the within-sample row products and checks up to 1,448 cycle inequalities per list. It covers both closed half-angle charts using strictly negative integer Bernstein bounds, first trying 2-cycles.
- [check.txt](check.txt) records both exclusion passes: hybrids visited 3,858 chart boxes (2,888 leaves closed by 2-cycles, 901 by longer cycles); pairs visited 80 boxes (61 and 3 leaves). Both reached at most depth 2.
- **Certified survivors:** 30 of 36 originals. The only excluded originals are list 1 (zero-based) of the blocks samples tagged `0/-1/1`, `0/1/-1` or `90/-1/-1`, at either radius. The log lists all survivors with exact chart sign and rational midpoint witnesses; original classification reached depth 14.
- Replay: `python3 -B -O Borsuk/agents/helpers/arcexact/check.py` from the repository root. Two capped runs gave identical output, with no unresolved inputs.

Scope: this concerns the rounded input lists and the fixed normals only. It does not exclude other rows or frames, or give a uniform bound for arbitrary compatible sets.

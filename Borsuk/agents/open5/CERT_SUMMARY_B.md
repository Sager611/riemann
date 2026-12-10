# CERT_SUMMARY_B — band B, r_B = 3256431/8695552 ≤ r ≤ 3/8 (agent a research track; cert_final_B.py)

dr5's band-B pipeline (COVERAGE_B.md; dr5 code and inputs read-only) re-run by open5 on remote; certificate text files (dr5 LEAN_IFACE.md §3–§5)
in Borsuk/agents/open5/aws/bandB/certB/ (gitignored, regenerate with bandB/mk_qB5.py + runB.sh), each verified by a research track ref_check.py
(exact, reads only the files) against DR5Q_B.txt.

| j | slice s_01 | tree leaves, cells 0–4 (DR5TREE OK) | cover (DR5COVER OK) |
|---|---|---|---|
| 0 | [0, 0.26] | 760 / 1194 / 1285 / 1110 / 928 | 362 inside, 1811 empty, 6 split |
| 1 | [0.26, 0.3] | 886 / 984 / 781 / 634 / 606 | 525 inside, 1668 empty, 7 split |
| 2 | [0.3, 0.34] | 823 / 1173 / 1061 / 830 / 746 | 637 inside, 1555 empty, 7 split |
| 3 | [0.34, 0.38] | 823 / 1229 / 1005 / 837 / 760 | 787 inside, 1476 empty, 12 split |
| 4 | [0.38, 0.42] | 886 / 1208 / 760 / 704 / 662 | 810 inside, 1407 empty, 9 split |
| 5 | [0.42, 0.46] | 795 / 1012 / 802 / 704 / 683 | 814 inside, 1408 empty, 9 split |
| 6 | [0.46, 0.5] | 809 / 1033 / 809 / 753 / 641 | 718 inside, 1515 empty, 10 split |
| 7 | [0.5, 0.54] | 809 / 984 / 893 / 886 / 669 | 617 inside, 1606 empty, 9 split |
| 8 | [0.54, 0.58] | 872 / 1082 / 907 / 893 / 676 | 531 inside, 1645 empty, 6 split |
| 9 | [0.58, 0.62] | 851 / 949 / 900 / 928 / 788 | 433 inside, 1755 empty, 7 split |
| 10 | [0.62, 0.66] | 872 / 914 / 970 / 963 / 865 | 312 inside, 1891 empty, 8 split |
| 11 | [0.66, 0.7] | 998 / 984 / 1187 / 1173 / 928 | 289 inside, 1934 empty, 9 split |
| 12 | [0.7, 0.74] | 1194 / 1082 / 1523 / 1460 / 1033 | 204 inside, 2003 empty, 8 split |
| 13 | [0.74, 0.78] | 1341 / 1229 / 1754 / 1768 / 1089 | 108 inside, 2083 empty, 7 split |
| 14 | [0.78, 0.92] | 900 / 914 / 1068 / 1061 / 1026 | 21 inside, 2126 empty, 4 split |

Trees: 72099 leaves, , worst exact piece bound -9.28e-08.  **ALL VERIFIED**

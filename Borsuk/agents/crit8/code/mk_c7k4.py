import json
N=28; S=[1,6,7,8,13,14]
SS={s%N for s in S}|{(-s)%N for s in S}
E=sorted({(min(u,v),max(u,v)) for u in range(N) for v in range(N) if u!=v and (v-u)%N in SS})
rec={'name':'C7[K4]','N':N,'S':S,'nv':N,'edges':E}
open('screens/c7k4.jsonl','w').write(json.dumps(rec)+'\n')
Es=set(E)
ok=all((((u%7)-(v%7))%7 in (0,1,6))==((min(u,v),max(u,v)) in Es) for u in range(N) for v in range(N) if u!=v)
print(len(E),'edges; matches C7[K4] block structure (block = k mod 7):',ok)


import json, glob, collections
recs = [json.loads(l) for f in sorted(glob.glob('Borsuk/agents/t4dep/aws/o5resid/r*.jsonl')) for l in open(f)]
def fam(n): return n.split('/')[0] if '/' in n else 'petersen'
def lvl(rec): return '0.99' if rec['T'] == 0.99 else ('0.95' if rec['T'] == 0.95 else 'tight')
agg = collections.defaultdict(lambda: collections.Counter())
for rc in recs:
    k = (lvl(rc),); c = rc['contacts']; a = agg[k]
    a['sets'] += 1; a['R2_viol'] += c['R2_viol']; a['R2_viol_W2'] += c['R2_viol_where_W2_predicts']; a['sets_R2_viol'] += c['R2_viol'] > 0
    a['core_vertices'] += c['core']; a['core_L>=4'] += c['core_list_hist'][4] + c['core_list_hist'][5]; a['core_L<=3'] += sum(c['core_list_hist'][:4])
    a['sets_core_nonempty'] += c['core'] > 0
    a['sets_resid_all_bip'] += c['resid_components_nontrivial'] == c['resid_nontrivial_bipartite']
    a['sets_core_all_bip'] += c['core_components'] == c['core_bipartite_components']
    a['nocontact_5core_nonempty'] += rc['no_contact_5core'] > 0
    for g in rc['generic']:
        a['gen_runs'] += 1; a['gen_R2_viol'] += g['R2_viol']; a['gen_runs_R2_viol'] += g['R2_viol'] > 0
        a['gen_core_vertices'] += g['core']; a['gen_runs_core_nonempty'] += g['core'] > 0
        a['gen_runs_resid_all_bip'] += g['resid_components_nontrivial'] == g['resid_nontrivial_bipartite']
for k in sorted(agg): print(k, dict(agg[k]))
# per family at 0.99: core size and composition
print('--- per family at T = 0.99 (contacts): sets, nonempty cores, core vertices, |L|>=4 share, all-bipartite residual sets; generic: nonempty-core runs / runs')
fa = collections.defaultdict(lambda: collections.Counter())
for rc in recs:
    if rc['T'] != 0.99: continue
    c = rc['contacts']; f = fam(rc['set']); a = fa[f]
    a['sets'] += 1; a['core_nonempty'] += c['core'] > 0; a['core_v'] += c['core']; a['core_L4'] += c['core_list_hist'][4] + c['core_list_hist'][5]
    a['resid_bip'] += c['resid_components_nontrivial'] == c['resid_nontrivial_bipartite']; a['maxcore'] = max(a['maxcore'], c['core'])
    for g in rc['generic']: a['gen_runs'] += 1; a['gen_core_nonempty'] += g['core'] > 0; a['gen_resid_bip'] += g['resid_components_nontrivial'] == g['resid_nontrivial_bipartite']
for f in sorted(fa): print(f, dict(fa[f]))
# where are R2 violations with contacts?
print('--- R2 violations with contacts (set, T, count):', [(rc['set'], rc['T'], rc['contacts']['R2_viol']) for rc in recs if rc['contacts']['R2_viol'] > 0][:30])
print('--- cores at 0.99 with nonempty core (set, core, hist, bipartite comps/comps):', [(rc['set'], rc['contacts']['core'], rc['contacts']['core_list_hist'], '%d/%d' % (rc['contacts']['core_bipartite_components'], rc['contacts']['core_components'])) for rc in recs if rc['T'] == 0.99 and rc['contacts']['core'] > 0][:60])

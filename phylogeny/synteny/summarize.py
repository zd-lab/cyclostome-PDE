"""Audit two focal neighborhoods. Run this file in the extracted folder with Python 3.9+."""
from pathlib import Path as P
from collections import defaultdict
import os, csv

def read(n):
    with open(n + '.tsv', encoding='utf-8-sig') as f:
        return list(csv.DictReader(f, delimiter='\t'))

def out(n, header, data):
    with open(n + '.tsv', 'w', encoding='utf-8-sig', newline='') as f:
        a = csv.writer(f, delimiter='\t', lineterminator='\n')
        a.writerow(header.split())
        a.writerows(data)
sp = ['Ebu', 'Eat', 'Pma', 'Lmo']
ref = {'EA61818': ('SEMA6-like', 'Eat00087'), 'g9054': ('NID-like', 'Ebu00146'), 'EA86015': ('NID-like', 'Eat00598')}
iv = {r['interval']: r for r in read('regions')}
gene = read('local_genes')
neigh = {}
tab = []
for target, (fam, k) in ref.items():
    gs = sorted([r for r in gene if r['interval'] == k], key=lambda r: int(r['start1']))
    at = [x['gene'] for x in gs].index(target)
    for pos, r in enumerate(gs):
        nei = r['gene']
        reg = iv[k]
        assert int(reg['start0']) < int(r['start1']) <= int(r['end1']) <= int(reg['end0'])
        neigh[nei] = (target, fam, k, r)
        tab.append([fam, target, reg['species'], k, reg['seqid'], nei, r['start1'], r['end1'], r['strand'], pos - at])
assert len(neigh) == 16
out('01_neighborhoods', 'family target species interval contig query start1 end1 strand relative_rank', tab)
m = defaultdict(lambda: defaultdict(list))
raw = []
for t in sp:
    seen = []
    for suffix in ['_GE.blast', '_g9065.blast']:
        for l in P(t + suffix).read_text().splitlines():
            if l.startswith('# Query:'):
                seen.append(l.split()[2])
            if not l or l.startswith('#'):
                continue
            q, n, k, a, z, qa, qz, alen, pid, e, score, fr = l.split()
            j = iv[k]
            i = int(j['start0'])
            a, z = sorted((int(a) + i, int(z) + i))
            assert j['species'] == t and i < a <= z <= int(j['end0']) and (float(e) <= 1e-05)
            center, fam, src, g = neigh[q]
            strand = '+' if int(fr) > 0 else '-'
            m[q, t][k].append((a, z, strand, int(qa), int(qz), float(e)))
            if src[:3] != t:
                raw.append([fam, center, src[:3], q, n, t, k, j['seqid'], a, z, strand, qa, qz, alen, pid, e, score])
    assert sorted(seen) == sorted(neigh)
out('02_cross_species_hits', 'family source_target source query query_length target_species interval contig start1 end1 strand query_from query_to alignment_length identity_pct Evalue bitscore', raw)
summary = []
locs = []
for q, (target, fam, k, g) in neigh.items():
    source = k[:3]
    assert any((max(a, int(g['start1'])) <= min(z, int(g['end1'])) and st == g['strand'] for a, z, st, *_ in m[q, source][k]))
    for t in sp:
        if t == source:
            continue
        l = m[q, t]
        a = [x for v in l.values() for x in v]
        summary.append([fam, target, source, q, t, len(l), len(a), min((i[3] for i in a), default='.'), max((i[4] for i in a), default='.'), max((i[4] - i[3] + 1 for i in a), default=0), min((i[5] for i in a), default='.')])
        if target != q:
            continue
        for key in sorted(l):
            flanks = [v for v, (c, *_) in neigh.items() if c == q and v != q and (key in m[v, t])]
            locs.append([fam, source, q, t, key, iv[key]['seqid'], len(l[key]), len(flanks), ','.join(flanks) or '.', ','.join((str(len(m[f, t])) for f in flanks)) or '.'])
out('03_query_by_species', 'family source_target source query target_species n_hit_intervals n_HSP min_query_position max_query_position longest_HSP_query_span best_Evalue', summary)
out('04_focal_and_flank_hits', 'family source focal_query target interval contig focal_HSPs n_flanking_queries flanking_queries n_intervals_hit_by_each_flank', locs)
print('Audited', len(neigh), 'queries across four taxa')

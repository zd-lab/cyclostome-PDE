"""Root the consensus and ML trees, classify both independently and export lineage-specific human GO inputs."""
from treecore import results, proc, sublist, write_tsv, fam
out = results / 'analysis'
out.mkdir(exist_ok=True)
L = {'B': 'Eptatretus', 'C': 'Petromyzontidae'}
species = {'B': {'E. burgeri', 'E. atami'}, 'C': {'P. marinus', 'L. morii'}}

def classify(ids, tr, c):

    def sp(a):
        return ids[a]['Original'].split('_')[0]
    red = {a for a in ids if ids[a]['GSG'] == '1'}
    ss = species[c]
    hits = []
    for p in tr.walk():
        if len(p.children) != 2 or set(map(sp, p.desc)) != ss:
            continue
        for left, right in (p.children, p.children[::-1]):
            if not left.desc <= red or not right.desc - red:
                continue
            r1 = set(map(sp, left.desc)) == ss
            r2 = not right.desc & red and set(map(sp, right.desc)) == ss
            if not (r1 or r2):
                continue
            hits.append((p, left, right, 'GSG+SRC' if r1 and r2 else 'GSG' if r1 else 'SRC'))
    return hits

def topic(i):
    return {12: 'NID1', 16: 'CDH2 CDH4', 18: 'CDH10 CDH12', 25: 'ITM2B', 29: 'SEMA4B', 32: 'ODAD2', 41: 'CDC42EP2 CDC42EP3', 44: 'PIAS1', 59: 'GJB3', 60: 'ARHGAP5 ARHGAP35', 61: 'FGF8', 64: 'IGF2'}.get(i, fam(i))

def gene(i, c):
    return (('GDF9' if c == 'B' else 'BMP15') if i == 27 else topic(i)).split()
runs = [i for i in range(11, 66) if i not in (48, 54, 55, 56)]
details = []
gl = []
summary = []
for panel, i in enumerate(runs, 13):
    ids, tr, ml, *unused = proc(i)
    figure = 'S%d' % panel
    for obj, kind in [(tr, 'consensus'), (ml, 'ML')]:
        (out / (figure + '.' + kind + '.nwk')).write_text(obj.newick({k: v['Source_ID'] for k, v in ids.items()}) + '\n', encoding='utf8')
    calls = mlcalls = ''
    for c in 'BC':
        hits = classify(ids, tr, c)
        if classify(ids, ml, c):
            mlcalls += c
        if not hits:
            continue
        calls += c
        for p, x, y, d in hits:
            details.append(dict(Figure=figure, panel=c, two_species_clade=d, union_UFBoot=p.sup or 'NA', GSG_UFBoot=x.sup or 'NA', sister_UFBoot=y.sup or 'NA', GSG_tips=sublist(x.desc, ids), sister_tips=sublist(y.desc, ids)))
        for g in gene(i, c):
            gl.append(dict(Figure=figure, family=fam(i), panel=c, lineage=L[c], human_symbol=g))
    summary.append(dict(Figure=figure, Run=i, Family=fam(i), consensus=calls or '-', ML=mlcalls or '-'))
write_tsv(out / 'tree_assignments.tsv', summary)
write_tsv(out / 'branch_evidence.tsv', details)
write_tsv(out / 'human_proxies.tsv', gl)
for c in 'BC':
    names = sorted({r['human_symbol'] for r in gl if r['panel'] == c})
    (out / (L[c] + '.txt')).write_text('\n'.join(names) + '\n', encoding='ascii')
    print(L[c], sum((c in r['consensus'] for r in summary)), 'families,', len(names), 'distinct human input genes')
print('Differences between ML and consensus:', [r['Figure'] for r in summary if r['ML'] != r['consensus']])

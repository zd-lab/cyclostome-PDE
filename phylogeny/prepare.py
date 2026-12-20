"""Prepare the original tip identifiers, root targets and run-specific input proteins from a curated family manifest."""
from pathlib import Path as P
import hashlib, json, re, os, csv, sys, collections

def iterfa(f):
    with open(f) as inp:
        id = None
        for line in inp:
            if line[0] == '>':
                if id:
                    yield (id, ''.join(seq))
                id = line[1:].split()[0]
                seq = []
            else:
                seq.append(line.strip().upper())
        if id:
            yield (id, ''.join(seq))
expected = [k for k in range(11, 66) if k not in (48, 54, 55, 56)]
if len(sys.argv) < 3:
    sys.exit('Usage: python prepare.py families.tsv proteins.fa [extra.fa ...]')
target = P(os.environ.get('TREE_RUNS', 'runs')).resolve()
by_run = collections.defaultdict(list)
with open(sys.argv[1], encoding='utf-8-sig', newline='') as inp:
    for row in csv.DictReader(inp, delimiter='\t'):
        by_run[int(row['Run'])].append(row)
assert set(by_run) == set(expected)
required = {r['Source_ID'] for rows in by_run.values() for r in rows}
seq = {}
for path in sys.argv[2:]:
    for k, s in iterfa(path):
        if k not in required:
            continue
        s = s.rstrip('*')
        assert re.fullmatch('[ACDEFGHIKLMNPQRSTVWYX]+', s), k
        assert k not in seq or seq[k] == s, 'Conflicting sequences for ' + k
        seq[k] = s
assert not required - set(seq), sorted(required - set(seq))
target.mkdir(exist_ok=False, parents=True)
refs = {}
for i, rows in sorted(by_run.items()):
    names = [r['Original'] for r in rows]
    assert len(names) == len(set(names)) == len({r['Source_ID'] for r in rows})
    assert len({r['Family'] for r in rows}) == 1
    assert sorted((int(r['Order']) for r in rows)) == list(range(1, len(rows) + 1))
    assert {r['Outgroup'] for r in rows} == {'1', '0'}
    order = [r['Original'] for r in sorted(rows, key=lambda r: int(r['Order']))]
    top = [r['Original'] for r in rows if r['Outgroup'] == '1']
    refs[i] = dict(family=rows[0]['Family'], full=names, order=order, top=top)
    sub = target / ('S%d' % i)
    sub.mkdir()
    with (sub / 'ids.tsv').open('w', encoding='utf8', newline='') as its, (sub / 'proteins.fa').open('w', encoding='ascii', newline='') as fa:
        ids = csv.writer(its, delimiter='\t', lineterminator='\n')
        ids.writerow(['ID', 'Original', 'Source_ID', 'Length', 'SHA256', 'GSG'])
        for j, r in enumerate(rows, 1):
            k = r['Source_ID']
            s = seq[k]
            m = r['Original']
            tip = 'T%03d' % j
            ids.writerow([tip, m, k, len(s), hashlib.sha256(s.encode()).hexdigest(), int('_PDE_' in m)])
            fa.write('>' + tip + '\n' + s + '\n')
(target / 'reference.json').write_text(json.dumps(refs, indent=1), encoding='utf8')

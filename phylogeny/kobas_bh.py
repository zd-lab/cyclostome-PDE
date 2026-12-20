"""Verify Benjamini-Hochberg values on unfiltered KOBAS exports and retain the study terms."""
from pathlib import Path as P
from decimal import Decimal
import re, sys, zipfile, csv, math, posixpath
from xml.etree import ElementTree as ET

def tabxml(f):
    z = zipfile.ZipFile(f)
    n = '{http://schemas.openxmlformats.org/spreadsheetml/2006/main}'
    a = [''.join((c.text or '' for c in q.iter(n + 't'))) for q in ET.fromstring(z.read('xl/sharedStrings.xml'))] if 'xl/sharedStrings.xml' in z.namelist() else []
    dd = []
    rid = '{http://schemas.openxmlformats.org/officeDocument/2006/relationships}id'
    targets = {r.attrib['Id']: r.attrib['Target'] for r in
               ET.fromstring(z.read('xl/_rels/workbook.xml.rels'))
               if r.get('Type', '').endswith('/worksheet') and r.get('TargetMode') != 'External'}
    for h in ET.fromstring(z.read('xl/workbook.xml')).find(n + 'sheets'):
        member = posixpath.normpath(posixpath.join('xl', targets[h.attrib[rid]])).lstrip('/')
        sh = ET.fromstring(z.read(member))
        rows = []
        for row in sh.find(n + 'sheetData'):
            line = {}
            for c in row.findall(n + 'c'):
                v = c.findtext(n + 'v', '')
                t0 = c.get('t')
                key = re.sub('[0-9]', '', c.get('r'))
                line[key] = a[int(v)] if t0 == 's' else ''.join((s.text or '' for s in c.iter(n + 't'))) if t0 == 'inlineStr' else v
            if any(line.values()):
                rows.append((int(row.get('r')), line))
        dd.append((h.get('name'), rows, sh, n))
    z.close()
    return dd

def write_tsv(path, rows, columns):
    with path.open('w', encoding='utf8', newline='') as f:
        out = csv.DictWriter(f, fieldnames=columns, delimiter='\t', lineterminator='\n')
        out.writeheader()
        out.writerows(rows)
if len(sys.argv) != 3:
    sys.exit('Usage: python kobas_bh.py unfiltered.xlsx output_dir')
work = P(sys.argv[2])
work.mkdir(parents=True, exist_ok=True)
sheets = tabxml(P(sys.argv[1]))
assert [g[0] for g in sheets] == ['Eptatretus', 'Petromyzontidae']

def valid6(rs):
    return [(k, r) for k, r in rs if re.fullmatch('GO:\\d{7}', r.get('C', ''))]
terms = ['GO:0008406', 'GO:0048599', 'GO:0007292', 'GO:0001541', 'GO:0007548', 'GO:0051321', 'GO:0007286', 'GO:0009566', 'GO:0008584', 'GO:0016055']
ordered = {g: j for j, g in enumerate(terms)}
results = []
points = []
changes = []
for name, rs, _, _ in sheets:
    v = valid6(rs)
    assert v and len(v) == len(set((r['C'] for k, r in v)))
    ranked = sorted(v, key=lambda z: Decimal(z[1]['F']))
    smallest = Decimal(1)
    qmap = {}
    for i in range(len(ranked), 0, -1):
        k, r = ranked[i - 1]
        smallest = min(smallest, Decimal(r['F']) * len(v) / i)
        qmap[k] = smallest
    pts = []
    rows = []
    for k, r in v:
        assert r['B'] == 'Gene Ontology' and 0 < int(r['D']) <= int(r['E']) and (len(set(r['H'].split('|'))) == int(r['D']))
        assert 0 < float(r['F']) <= float(r['G']) <= 1
        a = qmap[k]
        oldq = Decimal(r['G'])
        bad = abs(a - oldq) > Decimal('1e-9')
        if bad:
            changes.append((name, k, r['C'], oldq, a))
            newq = Decimal(format(a, '.12g'))
        else:
            newq = oldq
        chosen = r['C'] in ordered and newq < Decimal('0.05')
        assert Decimal('0') < newq <= Decimal(1)
        rec = dict(lineage=name, GO_ID=r['C'], term=r['A'], k=r['D'], K=r['E'], genes=r['H'], P=r['F'], BH_source=r['G'], BH_recalculated=str(a), BH=str(newq), RichFactor=int(r['D']) / int(r['E']), neg_log10_BH=-math.log10(float(newq)))
        rows.append(rec)
        if chosen:
            pts.append(rec)
    results += rows
    points += sorted(pts, key=lambda item: ordered[item['GO_ID']])
    print(name, len(rows), 'tested,', sum((Decimal(r['BH']) <= Decimal('0.05') for r in rows)), 'significant')
cols = list(results[0])
write_tsv(work / 'all_terms.tsv', results, cols)
write_tsv(work / 'Table_S22.tsv', [r for r in results if Decimal(r['BH']) <= Decimal('0.05')], cols)
write_tsv(work / 'Figure_4D.tsv', points, cols)
print('Adjusted values differing by more than 1e-9:', changes)

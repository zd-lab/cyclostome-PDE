"""Postprocess IQ-TREE trees without altering any split, support, or tip-to-tip distance."""
from pathlib import Path as P
import sys, os, csv, collections, itertools, math, statistics, json, re, io, hashlib
base = P(__file__).resolve().parent
from Bio import Phylo
from dataclasses import dataclass, field
from functools import lru_cache
results = P(os.environ.get('TREE_RUNS', 'runs')).resolve()
refs = {int(i): r for i, r in json.loads((results / 'reference.json').read_text(encoding='utf8')).items()}

def read(f):
    return P(f).read_text(encoding='utf8', errors='replace').strip()

def fasta(f):
    return {s.split()[0]: ''.join(s.splitlines()[1:]).upper() for s in read(f).split('>')[1:]}

def write_tsv(f, rows, columns=None):
    rows = list(rows)
    if not rows and columns is None:
        return
    with P(f).open('w', encoding='utf-8-sig', newline='') as h:
        z = csv.DictWriter(h, fieldnames=columns or list(rows[0]), delimiter='\t', lineterminator='\n')
        z.writeheader()
        z.writerows(rows)

def sid(n):
    return 'S%d' % n

def folder(i):
    return results / sid(i)

def fam(i):
    return refs[i]['family']

def load_ids(i):
    d = folder(i)
    t = list(csv.DictReader(io.StringIO(read(d / 'ids.tsv')), delimiter='\t'))
    assert [x['Original'] for x in t] == refs[i]['full'], i
    assert len(set((x['Source_ID'] for x in t))) == len(t)
    assert all((re.fullmatch('[A-Za-z0-9_\\.~-]+', x['Source_ID']) for x in t))
    return {x['ID']: x for x in t}

def canonical(x, allids):
    x = frozenset(x)
    return min(x, allids - x, key=lambda z: (len(z), sorted(z)))

def treeof(s):
    return Phylo.read(io.StringIO(s), 'newick')

def support(y):
    if y.is_terminal():
        return ''
    if y.confidence is not None:
        return '%g' % y.confidence
    return str(y.name or '')

def edges(s):
    t = treeof(s)
    g = collections.defaultdict(dict)
    for x in t.find_clades():
        for y in x.clades:
            assert y.branch_length is not None and y.branch_length >= 0
            g[x][y] = g[y][x] = (y.branch_length, support(y))
    assert all((len(g[x]) == 1 if x.is_terminal() else len(g[x]) >= 3 for x in g))
    return g

def splits(s):
    t = treeof(s)
    U = frozenset((x.name for x in t.get_terminals()))
    z = {}

    def fun(x):
        if x.is_terminal():
            return frozenset([x.name])
        tx = frozenset().union(*(fun(y) for y in x.clades))
        if 2 <= len(tx) <= len(U) - 2 and support(x):
            z[canonical(tx, U)] = support(x)
        return tx
    fun(t.root)
    return z

@dataclass(eq=False)
class Node:
    name: str = ''
    children: list = field(default_factory=list)
    length: float = 0.0
    sup: str = ''
    desc: frozenset = field(default_factory=frozenset)

    def walk(self):
        yield self
        for y in self.children:
            yield from y.walk()

    def tips(self):
        return [x for x in self.walk() if x.name]

    def newick(self, labels=None, root=True):
        if self.name:
            s = labels[self.name] if labels else self.name
        else:
            s = '(' + ','.join((x.newick(labels, False) for x in self.children)) + ')' + self.sup
        return s + (';' if root else ':%.12f' % self.length)

def root(i, text, ids):
    r = refs[i]
    g = edges(text)
    inv = {v['Original']: k for k, v in ids.items()}
    U = frozenset(ids)
    order = {inv[s]: j for j, s in enumerate(r['order'])}
    orig = frozenset((inv[s] for s in r['top']))
    assert set((x.name for x in g if x.is_terminal())) == set(ids)

    @lru_cache(None)
    def descendants(x, prev):
        if x.is_terminal():
            return frozenset([x.name])
        return frozenset().union(*(descendants(y, x) for y in g[x] if y != prev))

    def rank(x, y):
        a = descendants(x, y)
        return (len(a ^ orig), len(a - orig), min((order[s] for s in a)), tuple(sorted(a)))
    xx, yy = min(((x, y) for x in g for y in g[x]), key=lambda p: rank(*p))
    actual = descendants(xx, yy)
    bl, sup = g[xx][yy]

    def build(x, prev):
        a = descendants(x, prev)
        node = Node(name=x.name if x.is_terminal() else '', length=g[x][prev][0], sup=g[x][prev][1], desc=a)
        if len(a) > 1:
            subs = [build(y, x) for y in g[x] if y != prev]

            def inversions(ls):
                return sum((order[u] > order[v] for c1, c2 in itertools.combinations(ls, 2) for u in c1.desc for v in c2.desc))
            if len(subs) <= 6:
                node.children = list(min(itertools.permutations(subs), key=inversions))
            else:
                node.children = sorted(subs, key=lambda c: statistics.mean((order[x] for x in c.desc)))
        return node
    a, b = (build(xx, yy), build(yy, xx))
    a.length = b.length = bl / 2
    a.sup = ''
    out = Node(children=[a, b], desc=U)
    assert len(out.tips()) == len(ids) and set((x.name for x in out.tips())) == set(ids)
    assert splits(text) == splits(out.newick()), (i, splits(text), splits(out.newick()))
    t1, t2 = (treeof(text), treeof(out.newick()))
    for u, v in itertools.combinations(sorted(U), 2):
        assert abs(t1.distance(u, v) - t2.distance(u, v)) < 1e-08, (u, v)
    return (out, orig, actual)

def sublist(xs, ids):
    return ' | '.join((ids[x]['Original'] for x in sorted(xs)))

def supports_by_split(s):
    return {k: float(v.split('/')[-1]) for k, v in splits(s).items()}

def proc(i):
    ids = load_ids(i)
    d = folder(i)
    x = read(d / 'final.contree')
    y = read(d / 'final.treefile')
    tree, orig, ac = root(i, x, ids)
    ml, _, am = root(i, y, ids)
    return (ids, tree, ml, orig, ac, am)

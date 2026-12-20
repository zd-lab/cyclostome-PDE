"""Infer the 51 displayed trees with the archived run IDs and seeds. Run 49 used eight threads only for the final IQ-TREE search."""
from pathlib import Path as P
import sys, subprocess as sp, os, time, json, traceback, collections, hashlib, concurrent.futures as fut
home = P(os.environ.get('TREE_RUNS', 'runs')).resolve()
os.chdir(str(home))
bn = P(os.environ['TREE_TOOLS']).resolve()
os.environ.update(PATH=str(bn) + ':' + os.environ.get('PATH', ''), OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1', MKL_NUM_THREADS='1', JAVA_TOOL_OPTIONS='-XX:ActiveProcessorCount=1 -Xmx2g')
iq = str(bn / 'iqtree3')

def fa(f):
    d = {}
    for s in f.read_text().split('>')[1:]:
        ls = s.splitlines()
        k = ls[0].split()[0]
        assert k not in d
        d[k] = ''.join(ls[1:]).upper()
    return d

def task(no):
    fd = home / ('S%d' % no)
    name = fd.name
    start = time.time()

    def msg(tag):
        (fd / 'state').write_text('%s\t%d\t%.1f\n' % (tag, os.getpid(), time.time() - start))
        print(time.strftime('%Y-%m-%dT%H:%M:%S'), name, tag, '%.1f' % (time.time() - start), flush=True)

    def call(tag, cmd, out=None):
        msg(tag)
        with (fd / 'run.log').open('at') as log, (fd / (out or tag + '.txt')).open('w') as data:
            print(' '.join(cmd), file=log, flush=True)
            r = sp.run(cmd, stdout=data, stderr=log, cwd=str(fd))
            if r.returncode != 0:
                raise ValueError(tag + ' exit ' + str(r.returncode))

    def trimok(inp):
        m = fa(inp)
        assert set(m) == set(aa)
        assert len(set(map(len, m.values()))) == 1
        return (min((len(v.replace('-', '').replace('X', '')) for v in m.values())), len(next(iter(m.values()))))
    try:
        aa = fa(fd / 'proteins.fa')
        if not (fd / 'align.ok').exists():
            call('align', [str(bn / 'mafft'), '--localpair', '--maxiterate', '1000', '--thread', '1', '--quiet', 'proteins.fa'], 'aligned.fa')
            l = fa(fd / 'aligned.fa')
            assert set(l) == set(aa) and all((l[x].replace('-', '') == aa[x] for x in aa))
            (fd / 'align.ok').write_text('done')
        if not (fd / 'trim.ok').exists():
            for gap, ent, bb in [('0.5', '0.55', '3'), ('0.7', '0.65', '2'), ('0.9', '0.7', '1')]:
                call('trim', [str(bn / 'bmge'), '-i', 'aligned.fa', '-t', 'AA', '-h', ent, '-b', bb, '-g', gap, '-of', 'trimmed.fa'])
                count, width = trimok(fd / 'trimmed.fa')
                if count >= 20 and width >= 60:
                    break
            assert count > 0 and width >= 10, (count, width)
            (fd / 'trim.ok').write_text('\t'.join([gap, ent, bb, str(width), str(count)]))
        common = [iq, '-s', 'trimmed.fa', '-st', 'AA', '-T', '1', '-seed', str(245000 + no), '-keep-ident']
        if not (fd / 'guide.ok').exists():
            call('guide', common + ['-m', 'LG+F+G4', '-pre', 'guide'])
            assert (fd / 'guide.treefile').exists()
            (fd / 'guide.ok').write_text('done')
        if (home / 'guide_only').exists():
            return msg('guided')
        if not (fd / 'final.ok').exists():
            if no == 49:
                common[common.index('-T') + 1] = '8'
            call('PMSF', common + ['-m', 'LG+C60+F+G4', '-ft', 'guide.treefile', '-pre', 'final', '-B', '1000', '--alrt', '1000', '-bnni'])
            for name2 in ['final.iqtree', 'final.contree', 'final.treefile', 'final.sitefreq']:
                assert (fd / name2).stat().st_size > 20, name2
            (fd / 'final.ok').write_text('done')
        msg('done')
    except Exception:
        (fd / 'fail.txt').write_text(traceback.format_exc())
        msg('failed')
        raise
if __name__ == '__main__':
    nos = [int(x) for x in sys.argv[1:]] or [k for k in range(11, 66) if k not in {48, 54, 55, 56}]

    def rank(n):
        ss = fa(home / ('S%d' % n) / 'proteins.fa')
        return -sum((len(s) for s in ss.values())) * len(ss) ** 0.55
    order = [n for n in (11, 12, 15, 38, 33, 49, 62, 29) if n in nos] + [n for n in sorted(nos, key=rank) if n not in (11, 12, 15, 38, 33, 49, 62, 29)]
    with fut.ThreadPoolExecutor(max_workers=int(os.environ.get('FAMILIES', '1'))) as pool:
        list(pool.map(task, order))
    print('All tasks exited', flush=True)

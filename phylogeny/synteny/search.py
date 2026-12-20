"""Local homology support within pre-extracted, enriched intervals. No whole-genome search."""
import subprocess as sp, sys, os, hashlib, re
from pathlib import Path as P
tools = P(sys.argv[1])

def bin(name):
    return str(tools / (name + ('.exe' if os.name == 'nt' else '')))
queries = [l[1:].split()[0] for l in open('focal_queries.faa') if l.startswith('>')]
assert len(queries) == len(set(queries)) == 15
with open('blast_run.txt', 'w', encoding='utf8') as log:
    print(sp.check_output([bin('tblastn'), '-version'], text=True).strip(), file=log)
    for t in ('Ebu', 'Eat', 'Pma', 'Lmo'):
        db = [bin('makeblastdb'), '-in', t + '.fa', '-dbtype', 'nucl', '-out', t + '_GE']
        command = [bin('tblastn'), '-db', t + '_GE', '-query', 'focal_queries.faa', '-seg', 'yes', '-comp_based_stats', '2', '-num_threads', '4', '-evalue', '1e-5', '-max_target_seqs', '5000', '-outfmt', '7 qseqid qlen sseqid sstart send qstart qend length pident evalue bitscore sframe', '-out', t + '_GE.blast']
        for args in (db, command):
            print(P(args[0]).name, *args[1:], file=log, flush=True)
            cp = sp.run(args, stdout=sp.PIPE, stderr=sp.PIPE)
            if cp.returncode:
                print(cp.stderr.decode(errors='replace')[:600])
                sys.exit(1)
            if cp.stderr:
                print(cp.stderr.decode(errors='replace')[:500], file=log)
        lines = P(t + '_GE.blast').read_text().splitlines()
        assert [l.split()[2] for l in lines if l.startswith('# Query:')] == queries
        assert 'processed 15 queries' in lines[-1]
        print(t, sum((not l.startswith('#') for l in lines)), 'HSP', len(queries), 'queries', flush=True)
        cmd = command.copy()
        cmd[cmd.index('focal_queries.faa')] = 'g9065.faa'
        cmd[-1] = t + '_g9065.blast'
        print(P(cmd[0]).name, *cmd[1:], file=log, flush=True)
        sp.run(cmd, check=True)
        lines = P(t + '_g9065.blast').read_text().splitlines()
        assert '# Query: g9065' in lines and 'processed 1 queries' in lines[-1]

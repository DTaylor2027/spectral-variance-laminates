"""Replay the archived calculations on a temporary copy. Python 3.12 recommended."""
import argparse
import concurrent.futures
import difflib
import hashlib
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parent
CORE = {'research': 'verify audit transfer crosscheck', 'review': 'compare'}
FULL = {
    'review/additional-check': 'orthant test_orthant',
    'continuation': 'verify audit gains transfer identities matrix',
    'classic': 'verify audit limits monotone reachability joint physical occupancy',
    'research': 'verify audit transfer early oblique surface replication crosscheck',
    'review': 'compare prefix trials lift',
    'audit': 'physical_checks challenge',
}
FIXTURES = {'orthant': 'run', 'test_orthant': 'test'}
GENERATED = {'reachability': 'paths.json', 'joint': 'joint.json'}

def integrity():
    files = (ROOT/'SHA256SUMS').read_text(encoding='utf-8').splitlines()
    for line in files:
        digest, name = line.split('  ', 1)
        if hashlib.sha256((ROOT/name).read_bytes()).hexdigest() != digest:
            raise ValueError('Checksum mismatch for ' + name)
    print('SHA-256 verified for', len(files), 'files', flush=True)

def normalize(group, script, content):
    lines = content.strip().splitlines()
    if (group, script) in [('research','verify'), ('classic','verify'), ('research','early')]:
        return [line.rsplit(' ',1)[0] for line in lines]
    if group == 'continuation' and script in ('verify','audit'):
        return [re.sub(r' (built|elapsed|total) [0-9.e+-]+$', '', line) for line in lines]
    return lines

def run(work, group, names):
    env = dict(os.environ, PYTHONUTF8='1', OPENBLAS_NUM_THREADS='1',
               VECLIB_MAXIMUM_THREADS='1', OMP_NUM_THREADS='1')
    env.pop('PYTHONOPTIMIZE', None)
    for name in names.split():
        here = work/group
        filename = FIXTURES.get(name,name)+'.log'
        out = subprocess.run([sys.executable,'-B',name+'.py'], cwd=here, env=env,
                             stdout=subprocess.PIPE, encoding='utf-8', check=True).stdout
        (here/filename).write_text(out,encoding='utf-8')
        label = group+'/'+name
        expected = (ROOT/group/filename).read_text(encoding='utf-8')
        if label == 'continuation/matrix':
            if not out.startswith('16 numerical checks passed'):
                raise AssertionError(label)
            label += ' (numerical assertions only)'
        else:
            a, b = [normalize(group,name,s) for s in (expected,out)]
            if a != b:
                raise AssertionError(label+'\n'+'\n'.join(difflib.unified_diff(a,b,lineterm=''))[:1500])
        if name in GENERATED:
            data = GENERATED[name]
            if (here/data).read_bytes() != (ROOT/group/data).read_bytes():
                raise AssertionError('Regenerated file differs: '+data)
        print('PASS', label, flush=True)
    return len(names.split())

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    modes = parser.add_mutually_exclusive_group()
    modes.add_argument('--all',action='store_true',help='Include all programs. Requires NumPy.')
    modes.add_argument('--hashes',action='store_true',help='Check the manifest only.')
    parser.add_argument('--jobs',type=int,default=2,choices=range(1,7))
    args = parser.parse_args()
    if not __debug__:
        parser.error('Assertions must be enabled.')
    integrity()
    if args.hashes:
        return
    if args.all:
        import numpy
        print('NumPy',numpy.__version__,flush=True)
    with tempfile.TemporaryDirectory() as d:
        work = Path(d)
        for folder in ('research','continuation','classic','review','audit'):
            shutil.copytree(ROOT/folder, work/folder, ignore=shutil.ignore_patterns('*.log','__pycache__'))
        for data in GENERATED.values():
            (work/'classic'/data).unlink()
        with concurrent.futures.ThreadPoolExecutor(max_workers=args.jobs) as pool:
            tasks = [pool.submit(run,work,group,names) for group,names in (FULL if args.all else CORE).items()]
            count = sum(task.result() for task in tasks)
        if args.all:
            # Check the physical first-hit tensors against the regenerated law.
            count += run(work,'research','atg')
        print('PASS',count,'programs')
if __name__ == '__main__':
    main()

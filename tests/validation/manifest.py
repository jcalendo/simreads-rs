"""Golden manifest for cross-platform comparison.
Usage: python3 -I tests/validation/manifest.py LOGDIR > golden-manifest.tsv
Rows: kind, id, value. Diff two platforms' manifests with `diff` (sorted, platform header excluded)."""
import hashlib, glob, os, platform, re, subprocess, sys

d = sys.argv[1]
root = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))

def sh(cmd):
    try: return subprocess.run(cmd, shell=True, capture_output=True, text=True).stdout.strip()
    except Exception as e: return f'ERR {e}'

def sha(p):
    h = hashlib.sha256()
    with open(p, 'rb') as f:
        for b in iter(lambda: f.read(1 << 20), b''): h.update(b)
    return h.hexdigest()

print(f"#platform\t{platform.platform()}\t{platform.machine()}")
_r = subprocess.run(['Rscript', '-e', 'cat(R.version.string, R.version$platform, "Rsubread", as.character(packageVersion("Rsubread")), "sizeof.longdouble", .Machine$sizeof.longdouble)'], capture_output=True, text=True).stdout
print(f"#R\t{_r}")
print(f"#rustc\t{sh('rustc --version')}")
print(f"#simreads\t{sh(root + '/target/release/simreads --version')}\tgit {sh('git -C ' + root + ' rev-parse --short HEAD')}")
rows = []
for p in sorted(glob.glob(os.path.join(root, 'tests/data/rmath/*.txt'))):
    rows.append(('rmath_ref', os.path.basename(p), sha(p)))
for p in sorted(glob.glob(os.path.join(root, 'bench-data/*.fa.gz'))):
    rows.append(('input', os.path.basename(p), sha(p)))
pat = re.compile(r'^PASS\s+(\S+)\s+\((\d+) reads identical;[^;]*;(.*)\)$')
for log in sorted(glob.glob(os.path.join(d, '*.log'))):
    suite = os.path.basename(log)[:-4]
    for line in open(log, errors='replace'):
        line = line.rstrip('\n')
        m = pat.match(line)
        if m:
            tag, n, md5s = m.groups()
            rows.append(('sim', f'{suite}/{tag}', f'nreads={n} ' + ' '.join(
                re.sub(r'^.*\.rs_(R[12])\.fq=', r'\1=', x) for x in md5s.split())))
        elif line.startswith('PASS') and 'both error' in line:
            rows.append(('error', f"{suite}/{line.split()[1]}", 'both error'))
        elif line.startswith('PASS') and 'transcripts)' in line:
            rows.append(('scan', f"{suite}/{line.split()[1]}", 'identical'))
        elif line.startswith('FAIL'):
            rows.append(('FAIL', f"{suite}/{line.split()[1]}", line))
# scan tables themselves (simreads side)
for p in sorted(glob.glob(os.path.join(d, '*/scan/*.rs.tsv')) + glob.glob(os.path.join(d, 'scan/*.rs.tsv'))):
    rows.append(('scan_table', os.path.relpath(p, d), sha(p)))
for r in sorted(set(rows)): print('\t'.join(r))

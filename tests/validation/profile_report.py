"""Per-function CPU report from a samply profile.
Usage: python3 -I tests/validation/profile_report.py PROFILE.json.gz [TOP=25]
Record with: samply record --save-only --unstable-presymbolicate -r 4000 -o PROFILE.json.gz -- CMD...
(the .syms.json sidecar written next to the profile is required; build with
`cargo build --profile profiling` for symbols). Weights are CPU time (threadCPUDelta,
microseconds), so idle or blocked threads count nothing. Functions are symbol-table
functions: inlined callees are attributed to the function they were inlined into.
Prints, for each thread and then for all threads together: self and inclusive CPU per function."""
import bisect, collections, gzip, json, os, re, sys

path = sys.argv[1]
top = int(sys.argv[2]) if len(sys.argv) > 2 else 25
prof = json.load(gzip.open(path) if path.endswith('.gz') else open(path))
side = re.sub(r'\.json(\.gz)?$', '', path) + '.json.syms.json'
syms = json.load(open(side))
st = syms['string_table']
libsyms = {}
for e in syms['data']:
    tab = sorted(e['symbol_table'], key=lambda r: r['rva'])
    libsyms[e['debug_name']] = ([r['rva'] for r in tab], tab)

def short(name):
    # drop generic args and hashes: simreads::reads::produce_batches::h1234 -> reads::produce_batches
    name = re.sub(r'::h[0-9a-f]{16}$', '', name)
    name = re.sub(r'^simreads::', '', name)
    return name

def resolve(lib, rva):
    if lib not in libsyms:
        return f'{lib}+{rva:#x}'
    starts, tab = libsyms[lib]
    i = bisect.bisect_right(starts, rva) - 1
    if i >= 0 and rva < tab[i]['rva'] + max(tab[i]['size'], 1):
        return short(st[tab[i]['symbol']])
    return f'{lib}+{rva:#x}'

libs = prof['libs']
grand_self, grand_incl, grand_total = collections.Counter(), collections.Counter(), 0
rows = []
for th in prof['threads']:
    s = th['samples']
    if not s['length']:
        continue
    ft, fn, rt, sa, stk = th['frameTable'], th['funcTable'], th['resourceTable'], th['stringArray'], th['stackTable']
    names = []
    for f in range(ft['length']):
        func = ft['func'][f]
        res = fn['resource'][func]
        addr = ft['address'][f]
        if res is not None and res >= 0 and addr is not None and addr >= 0:
            lib = libs[rt['lib'][res]]['debugName']
            names.append(resolve(lib, addr))
        else:
            names.append(sa[fn['name'][func]])
    # stack -> list of frame names (leaf first)
    cache = {}
    def chain(x):
        out = []
        y = x
        while y is not None and y not in cache:
            out.append(y)
            y = stk['prefix'][y]
        base = cache[y] if y is not None else ()
        for z in reversed(out):
            base = base + (names[stk['frame'][z]],)
            cache[z] = base
        return cache[x]
    selfc, inclc, total = collections.Counter(), collections.Counter(), 0
    deltas = s.get('threadCPUDelta') or [1] * s['length']
    for x, d in zip(s['stack'], deltas):
        if x is None or not d:
            continue
        c = chain(x)  # root ... leaf
        total += d
        selfc[c[-1]] += d
        for n in set(c):
            inclc[n] += d
    if not total:
        continue
    label = f"{th['name']} tid {th['tid']}{' (main)' if th.get('isMainThread') else ''}"
    rows.append((total, label, selfc, inclc))
    grand_total += total
    grand_self.update(selfc)
    grand_incl.update(inclc)

def show(title, total, selfc, inclc):
    print(f'\n== {title}: {total / 1e6:.2f} CPU-s')
    print(f'  {"self s":>8} {"self%":>6}  {"incl s":>8} {"incl%":>6}  function')
    keys = [k for k, _ in selfc.most_common(top)]
    for k in keys:
        print(f'  {selfc[k] / 1e6:8.3f} {100 * selfc[k] / total:5.1f}%  {inclc[k] / 1e6:8.3f} {100 * inclc[k] / total:5.1f}%  {k}')

rows.sort(key=lambda r: -r[0])
print(f'profile: {os.path.basename(path)}; threads with CPU: {len(rows)}; total {grand_total / 1e6:.2f} CPU-s')
for total, label, selfc, inclc in rows:
    print(f'  {total / 1e6:8.3f} CPU-s  {label}')
show('all threads', grand_total, grand_self, grand_incl)
for total, label, selfc, inclc in rows:
    if total >= 0.02 * grand_total:
        show(label, total, selfc, inclc)

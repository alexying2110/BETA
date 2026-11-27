# Run under python2.7: prints JSON lines {"keys": [...], "order": [...], "hashes": [...]} for random key sets.
import json, random, sys
random.seed(int(sys.argv[1]) if len(sys.argv) > 1 else 0)
def rstr():
    p = random.choice(['NM_', 'NR_', 'EN', 'M0', 'chr', ''])
    return p + ''.join(random.choice('ABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789_') for _ in range(random.randint(0, 9)))
def rkey(kind):
    if kind == 's': return rstr()
    if kind == 'i': return random.randint(-10**12, 10**12)
    if kind == 'f': return random.choice([random.random() * 10 ** random.randint(-3, 9), float(random.randint(-1000, 1000))])
    return ('chr%d' % random.randint(1, 22), random.randint(0, 2 * 10**8), random.randint(0, 2 * 10**8), rstr(), round(random.random() * 300, 2))
out = []
for trial in range(60):
    kind = 'sift'[trial % 4]
    n = random.choice([1, 3, 5, 6, 7, 20, 100, 1000, 5000, 60000 if trial % 13 == 0 else 50])
    keys = [rkey(kind) for _ in range(n)]
    keys += random.sample(keys, min(len(keys), 5))  # duplicates
    d = {}
    for k in keys: d[k] = 1
    s = set(keys)
    enc = lambda k: list(k) if isinstance(k, tuple) else k
    print(json.dumps({'kind': kind, 'keys': [enc(k) for k in keys], 'dict': [enc(k) for k in d.keys()], 'set': [enc(k) for k in s], 'hashes': [hash(k) for k in keys[:50]]}))

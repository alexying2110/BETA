"""Compare a new BETA output dir against a golden dir. Usage: compare.py <golden_out> <new_out>

Rules (documented in PROGRESS.md / repo docs/gate.md):
* every golden file except *.pdf, motif images and motiflogos must exist in new and be byte-identical
* extra files in new are listed but allowed (BETA_METADATA.txt, *_function_prediction.txt)
"""
import filecmp, os, sys
gold, new = sys.argv[1:3]
SKIP_EXT = ('.pdf', '.png')
bad = 0
n = 0
for root, dirs, files in os.walk(gold):
    for f in files:
        g = os.path.join(root, f)
        rel = os.path.relpath(g, gold)
        if f.endswith(SKIP_EXT) or rel.startswith('motiflogos'):
            continue
        q = os.path.join(new, rel)
        n += 1
        if not os.path.exists(q):
            print('MISSING', rel); bad += 1
        elif not filecmp.cmp(g, q, shallow=False):
            print('DIFF   ', rel); bad += 1
extra = []
for root, dirs, files in os.walk(new):
    for f in files:
        rel = os.path.relpath(os.path.join(root, f), new)
        if not os.path.exists(os.path.join(gold, rel)):
            extra.append(rel)
print('%s: %d files compared, %d bad; extra in new: %s' % (os.path.basename(os.path.dirname(gold.rstrip('/'))), n, bad, ', '.join(sorted(extra)) or '-'))
sys.exit(1 if bad else 0)

"""Motif analysis of ``beta plus``: second half of the original ``BETA/motif_scan.py``
(``getsequence``, ``run_mis``, ``statistical_test``, ``out2html``) plus ``motif_clustering.py``.

Pipeline per peak group (up targets, down targets, non-target peaks):

1. three 200-bp windows per peak (left / middle / right of the centre) -> FASTA (:mod:`beta.fasta`);
2. ``misp`` known-motif scan with the Cistrome motif DB (max log-odds score per sequence);
3. per motif: Welch t-test middle > left and middle > right (:mod:`beta.motif_stats`);
4. pairwise comparisons (up vs non, down vs non, up vs down) of the middle-window scores;
5. tables (sorted like ``sort -t '\\t' -k7,7g``) and an HTML report with clustered motifs.

Several original bugs that change these tables are kept (see BUGS.md), most notably the
index/label mismatch in step 4, which needs Python 2 dict order (:mod:`beta.py2compat`).
"""
from __future__ import annotations

import ast
import math
import os
import shutil
import subprocess
import zipfile
from concurrent.futures import ThreadPoolExecutor
from typing import Dict, List, Optional, Sequence, Tuple
from xml.etree.ElementTree import ElementTree

import numpy

from . import resources
from .expression import DOWN, UP, BetaError
from .fasta import GenomeIndex, three_regions, write_regions_fasta
from .log import info
from .motif_html_templates import CLUSTER, NONTABLE, SUBTEMPLATE, TABLETITLE, TEMPLATE
from .motif_stats import middle_vs_flanks, parse_misp_all, two_sided
from .py2compat import py2_order
from .scan import scan_fasta

HEADER = 'MotifID\tSpecies\tSymbol\tDNA BindDom\tPSSM\tTscore\tPvalue\n'
PAIR_HEADER = 'MotifID\tSpecies\tSymbol\tDNA BindDom\\tPSSM\tTscore\tPvalue\n'  # sic: literal "\t"


# ------------------------------------------------------------------------------------------
# motif database (MotifParser.Parser, only the fields BETA uses)
# ------------------------------------------------------------------------------------------

def load_motif_db(xmlfile: str) -> Dict[str, dict]:
    tree = ElementTree()
    tree.parse(xmlfile)
    motifs: Dict[str, dict] = {}
    for pos in tree.findall('motif'):
        key = pos.get('id')
        d = {t: [e.text.strip() for e in pos.findall(t)] for t in ('dbd', 'description', 'species', 'symbol', 'synonym')}
        mats = []
        for ipssm in pos.findall('pssm'):
            plist = sorted(ipssm.findall('pos'), key=lambda x: int(x.get('num')))
            mats.append([[float(t.find(b).text.strip()) for b in 'ACGT'] for t in plist])
        d['pssm'] = mats
        motifs[key] = d
    return motifs


# ------------------------------------------------------------------------------------------
# sorting like `sort -t "\t" -k7,7g` (C locale)
# ------------------------------------------------------------------------------------------

def _g_key(line: str):
    f = line.rstrip('\n').split('\t')
    field = f[6] if len(f) > 6 else ''
    try:
        v = float(field)
        if math.isnan(v):
            raise ValueError
        return (1, v, line.encode('utf-8'))
    except ValueError:
        return (0, 0.0, line.encode('utf-8'))


def write_sorted_table(path: str, header: str, rows: Sequence[str]) -> None:
    lines = sorted([header] + list(rows), key=_g_key)
    with open(path, 'w') as fh:
        fh.writelines(lines)


def _row(motif: str, species: str, info_: dict, tscore: str, pvalue: str) -> str:
    return '%s\t%s\t%s\t%s\t%s\t%s\t%s\n' % (motif, species, ', '.join(info_['symbol']), ', '.join(info_['dbd']),
                                         str(info_['pssm']), tscore, pvalue)


# ------------------------------------------------------------------------------------------
# main entry
# ------------------------------------------------------------------------------------------

def species_of(genome: Optional[str]) -> str:
    if genome and genome.startswith('hg'):
        return 'Homo sapiens'
    if genome and genome.startswith('mm'):
        return 'Mus musculus'
    return 'NA'


def run_motif_analysis(cfg, selected: Sequence[str], groups: List[List[tuple]], scratch: str) -> None:
    species = species_of(cfg.genome)
    if species == 'NA':
        raise BetaError("Motif database is not provided for your species, skipped the motif part. "
                        "For motif analysis set -g to a human or mouse assembly (or hg/mm with -r).")
    flags = [('up' if s == UP else 'down') for s in selected] + ['non']
    # 1. sequences
    index = GenomeIndex(cfg.genome_fasta)
    fastas: List[Tuple[str, str, str]] = []  # (flag, loc, path)
    try:
        for flag, peaks in zip(flags, groups):
            regions = three_regions(peaks)
            for loc in ('middle', 'left', 'right'):
                fa = os.path.join(scratch, '%s_%s.fa' % (flag, loc))
                write_regions_fasta(index, regions[loc], fa)
                fastas.append((flag, loc, fa))
            info("get the fasta format sequence data of the three regions of %s" % flag)
    finally:
        index.close()
    # 2. motif scan
    info("run mis to do the known motif scan with cistrome motif database")
    db = resources.ref('references', 'cistrome.db')
    scores: Dict[Tuple[str, str], Dict[str, List[str]]] = {}

    def _scan(item):
        flag, loc, fa = item
        out = os.path.join(scratch, '%s_%s_all' % (flag, loc))
        scan_fasta(fa, db, 0.001, out, threads=1)
        return (flag, loc), parse_misp_all(out)

    with ThreadPoolExecutor(max_workers=max(1, cfg.threads)) as ex:
        for key, val in ex.map(_scan, fastas):
            scores[key] = val
    # 3./4. statistics
    motifinfo = load_motif_db(resources.ref('references', 'cistrome.xml'))
    resultdir = os.path.join(cfg.outdir, 'motifresult')
    if os.path.isdir(resultdir):
        shutil.rmtree(resultdir)
    os.makedirs(os.path.join(resultdir, 'img'))
    tables = statistical_test(flags, scores, motifinfo, species, scratch)
    # 5. report
    out2html(tables, cfg.motifnumber, resultdir, scratch)
    info("Done: find motif result in betamotif.html file")


def statistical_test(flags: Sequence[str], scores, motifinfo: Dict[str, dict], species: str,
                     scratch: str) -> Dict[str, str]:
    """Write the motif tables; return {table name: path} (UP_MOTIFS.txt, ...)."""
    info("T statistic test performed here to do the significance testing of every motif")
    tables: Dict[str, str] = {}
    middlescores: List[List[List[float]]] = []
    motifs: List[str] = []
    for flag in flags:
        motifscore: Dict[str, List[List[str]]] = {}
        for loc in ('left', 'middle', 'right'):  # sorted file names: left, middle, right
            for key, vals in scores[(flag, loc)].items():
                motifscore.setdefault(key, []).extend(vals)
        motifs = py2_order(motifscore.keys())
        rows, mscore = [], []
        for motif in motifs:
            sp = motifinfo[motif]['species']
            if len(sp) == 1 and sp[0] != species:
                continue
            left, middle, right = ([float(v) for v in motifscore[motif][i]] for i in range(3))
            mscore.append(middle)
            t, p = middle_vs_flanks(left, middle, right)
            rows.append(_row(motif, ', '.join(sp), motifinfo[motif], t, p))
        name = flag.upper() + '_MOTIFS.txt'
        path = os.path.join(scratch, name)
        write_sorted_table(path, HEADER, rows)
        tables[name] = path
        middlescores.append(mscore)
    # pairwise tests (original bug kept: label motifs[i] but scores of the i-th *kept* motif)
    pairs = []
    if 'up' in flags:
        pairs.append(('UP_NON_MOTIFS.txt', HEADER, middlescores[0], middlescores[-1]))
    if 'down' in flags:
        pairs.append(('DOWN_NON_MOTIFS.txt', HEADER, middlescores[-2], middlescores[-1]))
    if len(flags) == 3:
        pairs.append(('UPVSDOWN_MOTIFS.txt', PAIR_HEADER, middlescores[0], middlescores[1]))
    for name, header, ms1, ms2 in pairs:
        rows = []
        for i in range(len(middlescores[0])):
            motif = motifs[i]
            sp = motifinfo[motif]['species']
            if len(sp) == 1 and sp[0] != species:
                continue
            t, p = two_sided(ms1[i], ms2[i])
            rows.append(_row(motif, ', '.join(sp), motifinfo[motif], t, p))
        path = os.path.join(scratch, name)
        write_sorted_table(path, header, rows)
        tables[name] = path
    return tables


# ------------------------------------------------------------------------------------------
# clustering (motif_clustering.py + bayesian_motif_comp.py)
# ------------------------------------------------------------------------------------------

_CUTOFF = {0.25: lambda x: 0.1127 * x + 0.4485, 0.05: lambda x: 0.2461 * x + 0.7060,
           0.01: lambda x: 0.4260 * x + 0.5751, 0.001: lambda x: 0.6706 * x + 0.1165,
           0.0001: lambda x: 0.7301 * x + 0.2404}


def _pwm2ic(pwm) -> int:
    count = 0
    for pos in pwm:
        ic = 2
        for bp in pos:
            ic += bp * math.log(bp + 0.0000001, 2)
        if ic > 0.85:
            count += 1
    return count


def _log_e_p_standard(n):
    e_p = n + 1
    e_p /= numpy.tile(e_p.sum(1), (4, 1)).T
    return numpy.log(e_p)


def _blic_aligned(m1, m2) -> float:
    s1 = m1.sum(axis=1)
    s1 = 1.0 * (s1 == 0) + s1
    a1 = (m1.transpose() / s1).transpose()
    s2 = m2[0:m1.shape[0], ].sum(axis=1)
    s2 = 1.0 * (s2 == 0) + s2
    a2 = (m2[0:m1.shape[0], ].transpose() / s2).transpose()
    a12 = a1 + a2
    lp1, lp2, lp12 = _log_e_p_standard(a1), _log_e_p_standard(a2), _log_e_p_standard(a1 * a2)
    lbg = _log_e_p_standard(numpy.ones(a1.shape))
    return 2 * (a12 * lp12).sum() - (a1 * lp1 + a2 * lp2 + a12 * lbg).sum()


def blic_merge(m1, m2, cutoff: float = 0.05) -> bool:
    """``BLiC_score(...)[-1]``: should the two motifs be merged?"""
    n1, n2 = m1.shape[0], m2.shape[0]
    if n1 >= n2:
        a, b = m1, m2
    else:
        a, b = m2, m1
        n1, n2 = n2, n1
    max_score = -999
    brev = b[::-1, ::-1]
    for i in range(1 - n2, n1):
        if i < 0:
            bsub, brsub, asub = b[-i:, :], brev[-i:, :], a[:n2 + i, :]
        elif i <= n1 - n2:
            bsub, brsub, asub = b, brev, a[i:i + n2, :]
        else:
            bsub, brsub, asub = b[:n1 - i, :], brev[:n1 - i, :], a[i:, :]
        score = _blic_aligned(asub, bsub)
        score_r = _blic_aligned(asub, brsub)
        if score_r > score:
            score = score_r
        if score > max_score:
            max_score = score
    return bool(max_score >= _CUTOFF[cutoff](max(_pwm2ic(a), _pwm2ic(b))))


_MIS_COLS = ['id', 'synonym', 'dbd', 'zscore', 'species', 'pssm', 'logoImg', 'hits']


def _mis_rows(table: str, imgdir: str, cutoff: float, sign: int) -> List[dict]:
    """``get_mis_oneside`` / ``get_mis_twoside`` filtering (sign +1: tscore > 0, -1: < 0)."""
    if cutoff <= 1:
        pcut, ncut = cutoff, 1000
    else:
        pcut, ncut = 1, cutoff
    out, count = [], 0
    with open(table) as fh:
        for line in fh:
            if line.startswith('MotifID') or line.startswith(' '):
                continue
            f = line.strip().split('\t')
            t = float(f[-2])
            if float(f[-1]) <= pcut and count < ncut and (t > 0 if sign > 0 else t < 0):
                vals = [f[0], f[2], f[3], f[-1], f[1], f[4], os.path.join(imgdir, f[0] + '.png'), f[-2]]
                out.append(dict(zip(_MIS_COLS, vals)))
                count += 1
    return out


def _parser_table(rows: List[dict]) -> Dict[str, dict]:
    """``MotifParser.ParserTable`` on the intermediate table: values split on '|'."""
    motifs: Dict[str, dict] = {}
    for r in rows:
        d = {k: (v.split('|') if v else []) for k, v in r.items() if k != 'pssm'}
        d['pssm'] = ast.literal_eval(r['pssm']) if r['pssm'] else []
        motifs[r['id']] = d
    return motifs


def _cluster(rows: List[dict]) -> List[list]:
    """``motif_info2_oneside`` for one table: greedy merge of similar motifs (BLiC)."""
    motifs = _parser_table(rows)
    s2 = [motifs[k] for k in py2_order(motifs.keys())]
    s2 = sorted(s2, key=lambda x: float(x['zscore'][0]))
    i = 0
    while i < len(s2):
        logo = [s2[i]['synonym'][0]]
        dbd = [s2[i]['dbd'][0]]
        for j in range(len(s2) - 1, i, -1):
            pi, pj = s2[i]['pssm'], s2[j]['pssm']
            if len(pi) != 1 or len(pj) != 1:
                raise BetaError("motif %s or %s has no or several matrices" % (s2[i]['id'][0], s2[j]['id'][0]))
            if blic_merge(numpy.array(pi[0]), numpy.array(pj[0])):
                logo.append(s2[j]['synonym'][0])
                dbd.append(s2[j]['dbd'][0])
                del s2[j]
        s2[i]['synonym'] = logo
        s2[i]['dbd'] = dbd
        i += 1
    return [['; '.join(m['synonym']), '; '.join(m['dbd']), m['species'][0], str(m['zscore'][0]),
             str(m['hits'][0]), str(m['logoImg'][0])] for m in s2]


def _html_rows(output: List[list], logos: zipfile.ZipFile, imgdir: str) -> str:
    html = ''
    output.sort(key=lambda x: float(x[3]))
    names = set(logos.namelist())
    for mc in output:
        factorinput = ''.join(CLUSTER % f for f in mc[0].split('; '))
        dbdinput = ''.join(CLUSTER % d for d in mc[1].split('; '))
        img_id = os.path.split(mc[-1])[1]
        member = 'motiflogos/' + img_id
        if member in names:  # the original `cp` silently failed for missing logos
            with logos.open(member) as src, open(os.path.join(imgdir, img_id), 'wb') as dst:
                shutil.copyfileobj(src, dst)
        html += SUBTEMPLATE % (factorinput, dbdinput, mc[2], mc[3], mc[4], os.path.join('img', img_id))
    return html


def out2html(tables: Dict[str, str], motifnumber: float, resultdir: str, scratch: str) -> None:
    """``Motif_Scan.out2html``: HTML report + final tables in ``motifresult/``."""
    info('motif result will be in html format')
    imgdir = os.path.join(resultdir, 'img')
    logo_dir = os.path.join(os.path.dirname(resultdir), 'motiflogos')  # path recorded in tables
    logos = zipfile.ZipFile(resources.ref('templates', 'motiflogos.zip'))
    tabletitleup = tabletitledown = tabletitlecompare = None
    subcompare = None
    if 'UP_MOTIFS.txt' in tables:
        subups = [_html_rows(_cluster(_mis_rows(tables[t], logo_dir, motifnumber, +1)), logos, imgdir)
                  for t in ('UP_MOTIFS.txt', 'UP_NON_MOTIFS.txt')]
        tabletitleup = TABLETITLE
        for t in ('UP_MOTIFS.txt', 'UP_NON_MOTIFS.txt'):
            shutil.move(tables[t], os.path.join(resultdir, t))
    else:
        subups = [NONTABLE, NONTABLE]
        tabletitleup = ('<font size="5" color="yellow">This Factor has no Active Function to its target genes, '
                        'Skipped this part Motif Scan</font>')
        subcompare = NONTABLE
        tabletitlecompare = ('<font size="5" color="yellow">This Factor has no Active Function to its target '
                             'genes, Cannot do the comparision Motif Scan</font>')
    if 'DOWN_MOTIFS.txt' in tables:
        subdowns = [_html_rows(_cluster(_mis_rows(tables[t], logo_dir, motifnumber, +1)), logos, imgdir)
                    for t in ('DOWN_MOTIFS.txt', 'DOWN_NON_MOTIFS.txt')]
        tabletitledown = TABLETITLE
        for t in ('DOWN_MOTIFS.txt', 'DOWN_NON_MOTIFS.txt'):
            shutil.move(tables[t], os.path.join(resultdir, t))
    else:
        subdowns = [NONTABLE, NONTABLE]
        tabletitledown = ('<font size="5" color="yellow">This Factor has no Repressive Function to its target '
                          'genes, Skipped this part Motif Scan</font>')
        subcompare = NONTABLE
        tabletitlecompare = ('<font size="5" color="yellow">This Factor has no Repressive Function to its target '
                             'genes, Cannot do the comparision Motif Scan</font>')
    if 'UPVSDOWN_MOTIFS.txt' in tables:
        t = tables['UPVSDOWN_MOTIFS.txt']
        out = (_cluster(_mis_rows(t, logo_dir, motifnumber, +1))
               + _cluster(_mis_rows(t, logo_dir, motifnumber, -1)))
        subcompare = _html_rows(out, logos, imgdir)
        tabletitledown = TABLETITLE
        tabletitlecompare = TABLETITLE
        shutil.move(t, os.path.join(resultdir, 'DIFFERENTIAL_MOTIF_UP_DOWN.txt'))
    logos.close()
    html = TEMPLATE % (tabletitleup, subups[0], tabletitledown, subdowns[0], tabletitlecompare, subcompare,
                       tabletitleup, subups[1], tabletitledown, subdowns[1])
    with open(os.path.join(resultdir, 'betamotif.html'), 'w') as fh:
        fh.write(html)
    for f in ('script.js', 'styles.css'):
        shutil.copy(resources.ref('templates', f), os.path.join(resultdir, f))

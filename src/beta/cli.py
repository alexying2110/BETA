"""Command line interface: ``beta {basic,plus,minus}`` (kltk style) + the BETA 1.0.7 flags.

New style::

    beta basic peaks.bed -e diff_expr.txt -k LIM -g hg38 -o out/
    beta plus  peaks.bed -e diff_expr.txt -k LIM -g hg38 -f hg38.fa
    beta minus peaks/ -g hg38

Old style (still accepted, prints a deprecation note)::

    BETA basic -p peaks.bed -e diff_expr.txt -k LIM -g hg19 -n test -o basic
    BETA plus  -p peaks.bed -e diff_expr.txt -k LIM -g hg19 --gs hg19.fa
"""
from __future__ import annotations

import argparse
import glob
import os
import shutil
import signal
import sys
import time
from typing import List, Optional, Sequence

from . import __version__
from .expression import BetaError
from .log import error, info, set_quiet, warn
from .pipeline import DEFAULT_INFO, Config, run_basic, run_minus, run_plus

PEAK_EXTENSIONS = ('.bed', '.narrowpeak', '.broadpeak', '.txt', '.xls')

GENOME_ALIASES = {
    'hg38': 'hg38', 'grch38': 'hg38',
    'hg19': 'hg19', 'grch37': 'hg19',
    'hg18': 'hg18', 'ncbi36': 'hg18',
    'mm10': 'mm10', 'grcm38': 'mm10',
    'mm9': 'mm9', 'ncbim37': 'mm9',
}
#: plus also accepted "hg"/"mm" (other assemblies of human/mouse, with -r) in the original
PLUS_ONLY_GENOMES = {'hg': 'hg', 'mm': 'mm'}

SUBCOMMANDS = {
    'basic': 'Direct target prediction + activating/repressive function (peaks + differential expression)',
    'plus': 'basic + motif analysis on the target-associated peaks (needs a genome FASTA)',
    'minus': 'Regulatory-potential ranking of genes from peaks only',
}


def usage() -> str:
    lines = ["beta %s - Binding and Expression Target Analysis" % __version__, "",
             "usage: beta <subcommand> [args]", "", "subcommands:"]
    lines += ["  %-6s %s" % (k, v) for k, v in SUBCOMMANDS.items()]
    lines += ["", "Run 'beta <subcommand> -h' for the arguments of a subcommand."]
    return "\n".join(lines)


def normalize_genome(value: Optional[str], mode: str) -> Optional[str]:
    if value is None:
        return None
    table = dict(GENOME_ALIASES)
    if mode == 'plus':
        table.update(PLUS_ONLY_GENOMES)
    g = table.get(value.lower())
    if g is None:
        raise argparse.ArgumentTypeError(
            "unknown genome %r; valid options: %s (other assemblies: omit -g and give -r <refGene>)"
            % (value, ', '.join(sorted(set(table)))))
    return g


def expand_inputs(items: Sequence[str]) -> List[str]:
    """Files, globs and directories -> peak files with a valid extension; drop invalid ones."""
    out: List[str] = []
    for item in items:
        paths = sorted(glob.glob(item)) if any(c in item for c in '*?[') else [item]
        if not paths:
            sys.stderr.write("skipping %s: no match\n" % item)
        for p in paths:
            if os.path.isdir(p):
                for f in sorted(os.listdir(p)):
                    full = os.path.join(p, f)
                    if os.path.isfile(full) and f.lower().endswith(PEAK_EXTENSIONS):
                        out.append(full)
                continue
            if not os.path.isfile(p):
                sys.stderr.write("skipping %s: not a file\n" % p)
            elif not p.lower().endswith(PEAK_EXTENSIONS):
                sys.stderr.write("skipping %s: extension not one of %s\n" % (p, ', '.join(PEAK_EXTENSIONS)))
            elif os.path.getsize(p) == 0:
                sys.stderr.write("skipping %s: empty file\n" % p)
            else:
                out.append(p)
    seen = set()
    return [p for p in out if not (p in seen or seen.add(p))]


def _add_common(p: argparse.ArgumentParser, mode: str) -> None:
    p.add_argument('peaks', nargs='*', metavar='PEAKS',
                   help='peak BED files (>=5 columns: chrom start end name score; 3 columns accepted), '
                        'globs or directories')
    p.add_argument('-p', '--peakfile', action='append', default=[], metavar='BED',
                   help='(BETA 1.0.7 style) peak file; same as the positional argument')
    p.add_argument('-g', '--genome', metavar='GENOME',
                   help='hg38 | hg19 | hg18 | mm10 | mm9 (aliases grch38, grch37, grcm38, ...)%s'
                        % (' | hg | mm' if mode == 'plus' else ''))
    p.add_argument('-r', '--reference', metavar='REFGENE',
                   help='RefSeq annotation (name chrom strand txStart txEnd name2), for other assemblies')
    p.add_argument('-o', '--out', '--output', dest='out', metavar='DIR',
                   help='output directory (default: $PWD/<DATETIME>_beta)')
    p.add_argument('-n', '--name', help='prefix of output files (default: peak file name stem)')
    p.add_argument('-d', '--distance', type=int, default=100000,
                   help='peaks within this many bp of the TSS count (default: 100000)')
    p.add_argument('--bl', '--boundary', dest='boundary', action='store_true',
                   help='limit peaks by flanking CTCF boundaries (bundled for hg19, mm9)')
    p.add_argument('--bf', '--boundary-file', dest='boundaryfile', metavar='BED',
                   help='CTCF boundary BED (6 columns) for --bl on other genomes')
    p.add_argument('--pn', '--peak-number', dest='peaknumber', type=int, default=10000,
                   help='use the top N peaks by score (default: 10000)')
    p.add_argument('-q', '--quiet', action='store_true', help='no progress messages')
    if mode == 'minus':
        return
    p.add_argument('-e', '--diff_expr', '--expr', dest='exprfile', metavar='TABLE',
                   help='differential expression table (LIMMA, Cuffdiff, BETA-specific or other)')
    p.add_argument('-k', '--kind', choices=('LIM', 'CUF', 'BSF', 'O'),
                   help='expression table format: LIM limma, CUF cuffdiff, BSF BETA-specific, O other (--info)')
    p.add_argument('--info', dest='expr_info', metavar='ID,STATUS,FDR',
                   help='1-based columns of gene ID, status (logFC/t) and FDR (default: by -k)')
    p.add_argument('--gname2', '--symbols', dest='gname2', action='store_true',
                   help='gene IDs in the expression table are gene symbols')
    p.add_argument('--method', choices=('score', 'distance'), default='score',
                   help='function prediction by regulatory potential (score) or nearest-peak distance')
    p.add_argument('--df', '--diff-fdr', dest='diff_fdr', type=float, default=1.0,
                   help='FDR threshold for differentially expressed genes (default: 1)')
    p.add_argument('--da', '--diff-amount', dest='diff_amount', type=float, default=0.5,
                   help='top fraction (0-1) or number (>1) of up and of down genes (default: 0.5)')
    p.add_argument('-c', '--cutoff', type=float, default=0.001,
                   help='KS-test p cutoff for an up/down list to count as a target list (default: 0.001)')
    p.add_argument('--no-plot', dest='plot', action='store_false',
                   help='skip the PDF (no R needed for --method score)')
    if mode == 'plus':
        p.add_argument('-f', '--fasta', '--gs', dest='genome_fasta', metavar='FASTA',
                       help='genome sequence FASTA (required)')
        p.add_argument('--mn', '--motif-number', dest='motifnumber', type=float, default=10,
                       help='motifs in the HTML report: p cutoff (<=1) or number (>1) (default: 10)')
        p.add_argument('-t', '--threads', type=int, default=1, help='threads for motif statistics (default: 1)')


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(prog='beta', description='BETA: Binding and Expression Target Analysis')
    parser.add_argument('--version', action='version', version='%(prog)s ' + __version__)
    sub = parser.add_subparsers(dest='mode', metavar='{basic,plus,minus}')
    for mode, desc in SUBCOMMANDS.items():
        p = sub.add_parser(mode, help=desc, description=desc)
        _add_common(p, mode)
    return parser


def _default_name(peakfile: str) -> str:
    base = os.path.basename(peakfile)
    for ext in ('.bed', '.narrowPeak', '.broadPeak', '.txt', '.xls'):
        if base.endswith(ext):
            return base[:-len(ext)]
    return base


def resolve(args: argparse.Namespace, legacy: bool) -> List[Config]:
    """Validate arguments (original OptValidator) and build one Config per peak file."""
    mode = args.mode
    peaks = expand_inputs(list(args.peaks) + list(args.peakfile))
    if not peaks:
        raise BetaError("no valid peak file given")
    genome = normalize_genome(args.genome, mode)
    if (not genome or genome in ('hg', 'mm')) and not args.reference:
        raise BetaError("a genome (-g hg38|hg19|hg18|mm10|mm9) or a RefSeq annotation (-r) is required")
    for f, what in ((args.reference, '-r'), (args.boundaryfile, '--bf')):
        if f and not os.path.isfile(f):
            raise BetaError("cannot find %s file %s" % (what, f))
    if not genome and args.boundary and not args.boundaryfile:
        raise BetaError("--bl without a bundled genome needs --bf <CTCF boundary BED>")
    extra = {}
    if mode != 'minus':
        if not args.exprfile or not os.path.isfile(args.exprfile):
            raise BetaError("cannot find the differential expression file (-e)")
        if not args.kind:
            raise BetaError("-k/--kind is required (LIM, CUF, BSF or O)")
        if args.kind == 'O' and not args.expr_info:
            raise BetaError("-k O needs --info ID,STATUS,FDR columns")
        if args.diff_amount < 0:
            raise BetaError("--da must be >= 0")
        extra = dict(exprfile=os.path.abspath(args.exprfile), kind=args.kind,
                     expr_info=args.expr_info or DEFAULT_INFO[args.kind], gname2=args.gname2,
                     method=args.method, diff_fdr=args.diff_fdr, diff_amount=args.diff_amount,
                     cutoff=args.cutoff, plot=args.plot)
    if mode == 'plus':
        if not args.genome_fasta or not os.path.isfile(args.genome_fasta):
            raise BetaError("plus needs the genome FASTA (-f/--fasta, old: --gs)")
        if args.motifnumber < 0:
            raise BetaError("--mn must be >= 0")
        extra.update(genome_fasta=os.path.abspath(args.genome_fasta), motifnumber=args.motifnumber,
                     threads=max(1, args.threads))
    if args.out:
        base_out = os.path.abspath(args.out)
    elif legacy:
        base_out = os.path.join(os.getcwd(), 'BETA_OUTPUT')
    else:
        base_out = os.path.join(os.getcwd(), time.strftime('%Y%m%dT%H%M%S') + '_beta')
    cfgs = []
    for pk in peaks:
        name = args.name or ('NA' if legacy else _default_name(pk))
        outdir = base_out if len(peaks) == 1 else os.path.join(base_out, _default_name(pk))
        cfgs.append(Config(mode=mode, peakfile=os.path.abspath(pk), outdir=outdir, name=name, genome=genome,
                           reference=os.path.abspath(args.reference) if args.reference else None,
                           boundary=args.boundary,
                           boundaryfile=os.path.abspath(args.boundaryfile) if args.boundaryfile else None,
                           peaknumber=args.peaknumber, distance=args.distance,
                           rscript=shutil.which('Rscript'), **extra))
    return cfgs


def write_metadata(cfg: Config, argv: Sequence[str]) -> str:
    lines = ["date\t%s" % time.strftime('%Y-%m-%dT%H:%M:%S'), "version\tbeta %s" % __version__,
             "command\t%s" % ' '.join(argv)]
    for k, v in vars(cfg).items():
        if k != 'extra':
            lines.append("%s\t%s" % (k, v))
    text = "\n".join(lines) + "\n"
    with open(os.path.join(cfg.outdir, 'BETA_METADATA.txt'), 'w') as fh:
        fh.write(text)
    sys.stderr.write(text)
    return text


RUNNERS = {'basic': run_basic, 'plus': run_plus, 'minus': run_minus}


def main(argv: Optional[Sequence[str]] = None) -> int:
    argv = list(sys.argv[1:] if argv is None else argv)
    prog = os.path.basename(sys.argv[0]) or 'beta'
    if not argv:
        print(usage())
        return 1
    parser = build_parser()
    args = parser.parse_args(argv)
    if not args.mode:
        print(usage())
        return 1
    set_quiet(args.quiet)
    legacy = bool(args.peakfile) or prog == 'BETA'
    if legacy:
        warn("BETA 1.0.7-style invocation (-p/--gs/BETA_OUTPUT defaults) is deprecated; "
             "use: beta %s <peaks> ... -o <dir>" % args.mode)
    try:
        cfgs = resolve(args, legacy)
    except (BetaError, argparse.ArgumentTypeError) as e:
        error(str(e))
        return 1
    created: List[str] = []

    def on_interrupt(signum, frame):
        for d in created:
            shutil.rmtree(d, ignore_errors=True)
        sys.stderr.write("Interrupted; removed partial output.\n")
        os._exit(130)

    signal.signal(signal.SIGINT, on_interrupt)
    status = 0
    for cfg in cfgs:
        if not os.path.isdir(cfg.outdir):
            os.makedirs(cfg.outdir)
            created.append(cfg.outdir)
        write_metadata(cfg, [prog] + argv)
        try:
            t0 = time.time()
            RUNNERS[cfg.mode](cfg)
            info("Done in %.1f s: results in %s" % (time.time() - t0, cfg.outdir))
        except BetaError as e:
            error(str(e))
            status = 1
    return status


def legacy_main() -> int:
    """Entry point installed as ``BETA``."""
    sys.argv[0] = 'BETA'
    return main()


if __name__ == '__main__':
    sys.exit(main())

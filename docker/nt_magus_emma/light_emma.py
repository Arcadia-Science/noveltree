#!/usr/bin/env python3
"""Light EMMA: accurate, fast multiple sequence alignment of protein families with length-heterogeneous sequences.

Route (as benchmarked in noveltree/benchmarks/alignment-method-experiment):
  1. Split: backbone = up to --backbone-size sequences within +-25% of the median length (WITCH's rule); the rest are queries.
  2. Guide tree: FAMSA2 alignment of the backbone -> FastTree (-lg -fastest -nosupport). The FAMSA2 alignment is discarded.
  3. Backbone: MAGUS with that guide tree (-t) and --merge-samples merge samples (default 2).
  4. Queries: EMMA adds them with parallel MAFFT sub-problems, reusing the guide tree (-e). For >=2,500 sequences,
     an MMseqs2 profile prefilter limits HMM searches to candidates within 20 bits of each query's best profile score.
  5. Insertion-only columns (no backbone residue) are marked unaligned: lowercase (default) or removed (--insertions remove).
FastTree must be 2.2.0 built in double precision (the container provides it). No step retries with different settings;
any failure stops with a non-zero exit.

Small families: with no queries the backbone alignment is the output; with fewer than 10 backbone sequences (EMMA's minimum
subset size) all sequences are aligned in one MAGUS run with the same guide-tree route; 1-3 sequences use MAFFT L-INS-i.

Usage: light_emma.py -i family.fa -o family.aln.fa [-t 8] [--insertions lowercase|remove] [--report report.json]
"""
import argparse, hashlib, json, math, os, random, shutil, statistics, subprocess, sys, tempfile, time

MIN_BACKBONE = 10


def configure_prefilter(args, n_sequences, has_queries, env):
    """CLI settings override inherited EMMA environment variables, including when disabled."""
    enabled = has_queries and (args.prefilter == "on" or
                               (args.prefilter == "auto" and n_sequences >= args.prefilter_min_sequences))
    for key in ("EMMA_PREFILTER", "EMMA_PREFILTER_SENS", "EMMA_MMSEQS"):
        env.pop(key, None)
    settings = dict(mode=args.prefilter, enabled=enabled, min_sequences=args.prefilter_min_sequences,
                    bits=args.prefilter_bits, sensitivity=args.prefilter_sensitivity)
    if enabled:
        binary = shutil.which(args.mmseqs)
        if binary is None:
            sys.exit("light_emma: profile prefilter requires MMseqs2; use the packaged container or --prefilter off")
        algorithm = os.path.join(os.path.dirname(os.path.abspath(args.emma)), "src", "algorithm.py")
        patched = False
        if os.path.isfile(algorithm):
            with open(algorithm) as fh:
                patched = "def search_prefiltered(" in fh.read()
        if not patched:
            sys.exit("light_emma: EMMA lacks the profile-prefilter patch; rebuild the packaged container")
        env.update(EMMA_PREFILTER=f"within:{args.prefilter_bits:g}",
                   EMMA_PREFILTER_SENS=f"{args.prefilter_sensitivity:g}", EMMA_MMSEQS=binary)
        settings["binary"] = binary
    return settings


def check_resume(workdir, resume, settings):
    """Do not reuse cached searches or alignments after changing inputs or settings."""
    path = os.path.join(workdir, "run-settings.json")
    if resume:
        if os.path.exists(path):
            with open(path) as fh:
                if json.load(fh) != settings:
                    sys.exit("light_emma: resume inputs/settings differ; use the original settings or a new --workdir")
        elif any(os.path.exists(os.path.join(workdir, name)) for name in ("gt.nwk", "bb.aln", "out.fa", "eo")):
            sys.exit("light_emma: cannot verify legacy resume settings; use a new --workdir")
    elif any(os.path.exists(os.path.join(workdir, name)) for name in ("gt.nwk", "bb.aln", "out.fa", "eo")):
        sys.exit("light_emma: workdir contains an earlier run; use --resume or a new --workdir")
    with open(path, "w") as fh:
        json.dump(settings, fh, indent=2)


def read_fasta(path):
    names, seqs, cur = [], [], None
    for line in open(path):
        line = line.rstrip()
        if not line: continue
        if line.startswith(">"):
            names.append(line[1:].split()[0]); seqs.append([]); cur = seqs[-1]
        elif cur is not None:
            cur.append(line.strip())
    return names, ["".join(s) for s in seqs]


def write_fasta(path, names, seqs):
    with open(path, "w") as fh:
        for n, s in zip(names, seqs): fh.write(f">{n}\n{s}\n")


def run(cmd, cwd, env=None, log=None):
    t0 = time.monotonic()
    r = subprocess.run(cmd, shell=True, cwd=cwd, env=env, capture_output=True, text=True)
    dt = round(time.monotonic() - t0, 1)
    if log is not None: log.append(dict(cmd=cmd, wall_s=dt, rc=r.returncode))
    if r.returncode != 0:
        sys.exit(f"light_emma: step failed (exit {r.returncode}): {cmd}\n{(r.stdout + r.stderr)[-3000:]}")
    return r


def split_backbone(names, seqs, cap, seed):
    L = [len(s) for s in seqs]; m = statistics.median(L)
    cand = [i for i, l in enumerate(L) if 0.75 * m <= l <= 1.25 * m]
    rng = random.Random(seed); rng.shuffle(cand); bb = set(cand[:cap])
    return [i for i in range(len(names)) if i in bb], [i for i in range(len(names)) if i not in bb]


def index_fasta(fh):
    """Byte offset and line count of every record. All rows of an alignment have the same width, so once the first
    single-line record is seen, each sequence line is skipped with a seek (checked by the '>' that must follow) instead of
    being read; multi-line records are walked line by line."""
    idx, name, off, nl, W = {}, None, 0, 0, None
    fh.seek(0)
    while True:
        line = fh.readline()
        if not line or line.startswith(b">"):
            if name is not None: idx[name] = (off, nl)
            if not line: break
            name, off, nl = line[1:].split()[0].decode(), fh.tell(), 0
            if W is not None:   # try to skip a one-line sequence of the known width
                fh.seek(off + W + 1)
                if fh.read(1) in (b">", b""):
                    fh.seek(off + W + 1); nl = 1; continue
                fh.seek(off)
        else:
            nl += 1
            if W is None and nl == 1: W = len(line.rstrip(b"\r\n"))
            elif nl == 2: W = -1   # multi-line records: never skip
    return idx


def read_record(fh, off, nl):
    fh.seek(off)
    return fh.readline().rstrip(b"\r\n") if nl == 1 else b"".join(fh.readline().strip() for _ in range(nl))


def finalize(aln_path, names, seqs, orig_names, queries, insertions, out_path):
    """Check every sequence's residues against the input, find insertion-only columns (no backbone residue) and write the
    output in input order: insertion-only columns lowercased, or removed. Each row is read from disk once (backbone rows
    twice) and handled with C-level bytes and NumPy operations; memory is one row plus a few column masks, so alignments of
    tens of thousands of sequences by ~10^6 columns take about as long as reading and writing the file."""
    import numpy as np
    GAP = np.zeros(256, dtype=bool); GAP[[ord("-"), ord(".")]] = True
    with open(aln_path, "rb") as fh:
        idx = index_fasta(fh)
        if set(idx) != set(names) or len(idx) != len(names): sys.exit("light_emma: output sequence set differs from input")
        W = None
        def row_of(n):
            nonlocal W
            r = read_record(fh, *idx[n])
            if W is None: W = len(r)
            if len(r) != W: sys.exit("light_emma: output rows differ in length")
            return r
        # column masks: backbone residue present (insertion-only columns are the rest); any residue (remove mode, no queries)
        bb = [n for n in names if n not in queries]
        has_res = None
        for n in (bb if queries else []):
            m = ~GAP[np.frombuffer(row_of(n), dtype=np.uint8)]
            has_res = m if has_res is None else (has_res | m)
        if queries:
            ins = ~has_res
        else:
            W = len(row_of(names[0])); ins = np.zeros(W, dtype=bool)
        if insertions == "remove":
            if queries: keep = np.flatnonzero(has_res)       # kept columns all hold a backbone residue
            else:
                any_res = np.zeros(W, dtype=bool)
                for n in names: any_res |= ~GAP[np.frombuffer(row_of(n), dtype=np.uint8)]
                keep = np.flatnonzero(any_res)
        else:
            lower_bit = (ins.astype(np.uint8) << 5)           # 0x20 on insertion-only columns: lowercases letters, gaps unchanged
        with open(out_path, "wb", buffering=1 << 24) as out:
            for n, on, s in zip(names, orig_names, seqs):
                r = row_of(n).upper()
                if r.translate(None, b"-.") != s.encode():
                    sys.exit(f"light_emma: residues changed for {on}")
                a = np.frombuffer(r, dtype=np.uint8)
                # removed columns drop their residues, as in noveltree's handling of WITCH's masked output
                a = a[keep] if insertions == "remove" else (a | lower_bit)
                out.write(b">" + on.encode() + b"\n"); out.write(a.tobytes()); out.write(b"\n")
    return W, int(ins.sum())

def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("-i", "--input", required=True, help="unaligned protein FASTA")
    ap.add_argument("-o", "--output", required=True, help="output alignment FASTA")
    ap.add_argument("-t", "--threads", type=int, default=8)
    ap.add_argument("--backbone-size", type=int, default=1000)
    ap.add_argument("--merge-samples", type=int, default=2, help="MAGUS merge samples (-r); 2 = light")
    ap.add_argument("--insertions", choices=("lowercase", "remove"), default="lowercase",
                    help="insertion-only columns: lowercase (unaligned, WITCH convention) or removed")
    ap.add_argument("--mafft-workers", type=int, default=0,
                    help="EMMA MAFFT --add sub-problems run at once, largest first (threads split between them); "
                         "default = --threads (one single-threaded MAFFT per core); 1 = EMMA's original sequential schedule")
    ap.add_argument("--subproblem-size", type=int, default=200,
                    help="EMMA: maximum queries per MAFFT --add sub-problem (default 200; EMMA's own default is 500)")
    ap.add_argument("--prefilter", choices=("auto", "on", "off"), default="auto",
                    help="MMseqs2 profile prefilter: auto enables it for >=2,500 input sequences; on forces it for query addition")
    ap.add_argument("--prefilter-min-sequences", type=int, default=2500, help="input-size threshold in auto mode (default 2500)")
    ap.add_argument("--prefilter-bits", type=float, default=20,
                    help="retain profiles within this many bits of the best size-adjusted profile score (default 20)")
    ap.add_argument("--prefilter-sensitivity", type=float, default=5.7, help="MMseqs2 search sensitivity (default 5.7)")
    ap.add_argument("--mmseqs", default=os.environ.get("LIGHT_EMMA_MMSEQS", "mmseqs"), help="MMseqs2 executable")
    ap.add_argument("--seed", default="light-emma", help="seed for the random backbone choice")
    ap.add_argument("--report", help="write a JSON report (steps, timings, counts)")
    ap.add_argument("--workdir", help="keep intermediate files here (default: temporary, deleted)")
    ap.add_argument("--resume", action="store_true",
                    help="with --workdir: reuse a finished guide tree and backbone, and let EMMA skip finished sub-problems")
    ap.add_argument("--famsa", default=os.environ.get("LIGHT_EMMA_FAMSA", "famsa"))
    ap.add_argument("--fasttree", default=os.environ.get("LIGHT_EMMA_FASTTREE", "FastTreeMP"))
    ap.add_argument("--magus", default=os.environ.get("LIGHT_EMMA_MAGUS", "magus.py"))
    ap.add_argument("--emma", default=os.environ.get("LIGHT_EMMA_EMMA", "/opt/EMMA/emma.py"))
    ap.add_argument("--mafft", default=os.environ.get("LIGHT_EMMA_MAFFT", "mafft"))
    ap.add_argument("--python", default=os.environ.get("LIGHT_EMMA_PYTHON", "python3"),
                    help="interpreter with MAGUS's and EMMA's dependencies")
    a = ap.parse_args()

    if a.threads < 1 or a.backbone_size < MIN_BACKBONE or a.merge_samples < 1 or a.subproblem_size < 1:
        ap.error("threads, merge samples, and subproblem size must be positive; backbone size must be at least 10")
    if a.mafft_workers < 0 or a.mafft_workers > a.threads:
        ap.error("mafft workers must be between 0 (automatic) and the thread count")
    if a.prefilter_min_sequences < 1 or not math.isfinite(a.prefilter_bits) or a.prefilter_bits < 0:
        ap.error("prefilter minimum sequences must be positive and the bit window finite and nonnegative")
    if not math.isfinite(a.prefilter_sensitivity) or not 1 <= a.prefilter_sensitivity <= 7.5:
        ap.error("prefilter sensitivity must be between 1 and 7.5")
    if a.resume and not a.workdir:
        ap.error("--resume requires --workdir")

    if a.mafft_workers <= 0: a.mafft_workers = a.threads
    t_start = time.monotonic()
    names, raw = read_fasta(a.input)
    if not names: sys.exit("light_emma: input has no sequences")
    if len(set(names)) != len(names): sys.exit("light_emma: duplicate sequence names in input")
    seqs = ["".join(c for c in s if c.isalpha()).upper() for s in raw]
    if any(not s for s in seqs): sys.exit("light_emma: empty sequence in input")
    a.input, a.output = os.path.abspath(a.input), os.path.abspath(a.output)
    if a.workdir: a.workdir = os.path.abspath(a.workdir)
    # tools downstream parse names in trees (DendroPy rewrites underscores, quotes, |, etc.): run on simple internal IDs
    orig_names, names = names, [f"s{i}" for i in range(len(names))]
    wd = a.workdir or tempfile.mkdtemp(prefix="light_emma_")
    os.makedirs(wd, exist_ok=True)
    env = dict(os.environ, HOME=wd, OMP_NUM_THREADS=str(a.threads), EMMA_MAFFT_WORKERS=str(a.mafft_workers))
    bb, q = split_backbone(names, seqs, a.backbone_size, a.seed)
    prefilter = configure_prefilter(a, len(names), len(bb) >= MIN_BACKBONE and bool(q), env)
    resume_settings = dict(schema=1, sequences=list(zip(orig_names, [hashlib.sha256(s.encode()).hexdigest() for s in seqs])),
                           backbone_size=a.backbone_size, merge_samples=a.merge_samples, seed=a.seed,
                           subproblem_size=a.subproblem_size, threads=a.threads, mafft_workers=a.mafft_workers,
                           insertions=a.insertions, prefilter=prefilter,
                           tools={k: getattr(a, k) for k in ("famsa", "fasttree", "magus", "emma", "mafft", "python")})
    # JSON represents tuples as lists; normalize before comparing with a saved manifest.
    check_resume(wd, a.resume, json.loads(json.dumps(resume_settings)))
    log, T = [], a.threads
    report = dict(input=a.input, n_sequences=len(names), threads=T, merge_samples=a.merge_samples, mafft_workers=a.mafft_workers,
                  subproblem_size=a.subproblem_size, prefilter=prefilter)

    def done(*fs): return a.resume and all(os.path.exists(os.path.join(wd, f)) and os.path.getsize(os.path.join(wd, f)) > 0 for f in fs)

    def guide_tree(fa):
        if done("gt.nwk"): log.append(dict(cmd="guide tree (resumed)", wall_s=0, rc=0)); return
        run(f"{a.famsa} -t {T} {fa} gt.aln", wd, env, log)
        run(f"{a.fasttree} -lg -nosupport -fastest -quiet gt.aln > gt.nwk", wd, env, log)
        if os.path.getsize(os.path.join(wd, "gt.nwk")) == 0: sys.exit("light_emma: empty guide tree")

    def magus(fa, out):
        if done(out): log.append(dict(cmd="MAGUS (resumed)", wall_s=0, rc=0)); return
        subprocess.run(f"rm -rf {os.path.join(wd, 'mg')}", shell=True)
        r = "" if a.merge_samples == 10 else f"-r {a.merge_samples}"
        run(f"{a.python} {a.magus} -d mg -i {fa} -o {out} -np {T} -t gt.nwk {r}", wd, env, log)

    if len(names) <= 3:
        write_fasta(os.path.join(wd, "all.fa"), names, seqs)
        run(f"{a.mafft} --localpair --maxiterate 1000 --quiet --thread {T} all.fa > out.fa", wd, env, log)
        route, out_path, queries = "mafft-linsi", os.path.join(wd, "out.fa"), set()
    else:
        report.update(n_backbone=len(bb), n_queries=len(q))
        if len(bb) < MIN_BACKBONE or not q:
            write_fasta(os.path.join(wd, "all.fa"), names, seqs)
            guide_tree("all.fa"); magus("all.fa", "out.fa")
            route, out_path, queries = "magus-only", os.path.join(wd, "out.fa"), set()
        else:
            write_fasta(os.path.join(wd, "bb.fa"), [names[i] for i in bb], [seqs[i] for i in bb])
            write_fasta(os.path.join(wd, "q.fa"), [names[i] for i in q], [seqs[i] for i in q])
            guide_tree("bb.fa"); magus("bb.fa", "bb.aln")
            emma_dir = os.path.dirname(os.path.abspath(a.emma))
            eo = os.path.join(wd, "eo")
            # EMMA resumes safely only once its HMM searches are complete (it skips finished MAFFT sub-problems);
            # a run interrupted before the MAFFT stage restarts EMMA from the decomposition
            if os.path.isdir(eo) and not (a.resume and os.path.isdir(os.path.join(eo, "sub-alignments"))):
                shutil.rmtree(eo)
            run(f"{a.python} {a.emma} -b {wd}/bb.aln -e {wd}/gt.nwk -q {wd}/q.fa -d {wd}/eo -o aligned.fasta -t {T} --molecule amino --subproblem-size {a.subproblem_size}",
                emma_dir, env, log)
            route, out_path, queries = "light-emma", os.path.join(wd, "eo", "aligned.fasta"), {names[i] for i in q}
    report["route"] = route

    t_fin = time.monotonic()
    W, n_ins = finalize(out_path, names, seqs, orig_names, queries, a.insertions, a.output)
    log.append(dict(cmd="check residues + mark insertion-only columns (streamed)", wall_s=round(time.monotonic() - t_fin, 1), rc=0))
    report.update(columns=W, insertion_only_columns=n_ins)
    report.update(output=a.output, insertions=a.insertions, steps=log, wall_s=round(time.monotonic() - t_start, 1))
    if a.report: json.dump(report, open(a.report, "w"), indent=1)
    if not a.workdir: shutil.rmtree(wd, ignore_errors=True)


if __name__ == "__main__":
    main()

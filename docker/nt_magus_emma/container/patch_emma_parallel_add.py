"""Patch EMMA (commit 68be952) so its MAFFT --add sub-problems can run concurrently.

EMMA aligns each sub-problem with one `mafft --localpair --maxiterate 1000 --thread <num_cpus> --add ...` at a time.
With EMMA_MAFFT_WORKERS = W > 1, W sub-problems run at once, each with max(1, num_cpus // W) MAFFT threads. Every
sub-problem uses the same MAFFT command and inputs and writes its own file; outputs are collected in the original order,
so only the scheduling changes. EMMA_MAFFT_WORKERS unset or 1 keeps EMMA's original sequential behaviour.
EMMA_MAFFT_THREADS, if set, overrides the MAFFT thread count per sub-problem (e.g. to oversubscribe the cores).
With W > 1, the largest sub-problems are started first (EMMA_MAFFT_ORDER=input keeps EMMA's order).
Usage: python3 patch_emma_parallel_add.py /opt/EMMA/src/aligner.py"""
import sys

path = sys.argv[1]
src = open(path).read()
start = src.index("    with tqdm(total=len(queued_paths), **tqdm_styles) as pbar:")
end = src.index("    time_aln = time.time() - start")
new = '''    workers = int(os.environ.get('EMMA_MAFFT_WORKERS', '1'))
    threads = Configs.num_cpus if workers <= 1 else max(1, Configs.num_cpus // workers)
    if os.environ.get('EMMA_MAFFT_THREADS'): threads = int(os.environ['EMMA_MAFFT_THREADS'])

    def _run_one(path):
        alignment_ind, subproblem_ind, subaln_path, out_path, temp_out_path \\
                = getSubproblemArguments(outdir, path)
        if not (os.path.exists(subaln_path) and os.path.exists(path)):
            raise FileNotFoundError('Either {} or {} not found!'.format(subaln_path,
                path))
        if not (os.path.exists(out_path) and os.stat(out_path).st_size != 0):
            cmd = '{} --localpair --maxiterate 1000 --quiet --thread {} --add {} {} > {}; mv {} {}'.format(
                    Configs.mafftpath, threads, path,
                    subaln_path, temp_out_path,
                    temp_out_path, out_path)
            Configs.debug('[MAFFT-add] Command used: {}'.format(cmd))
            os.system(cmd)
        # ensure outputs are all upper cases
        aln = Alignment(); aln.read_file_object(out_path)
        for taxon in aln.keys():
            aln[taxon] = aln[taxon].upper()
        aln.write(out_path, 'FASTA')
        del aln
        Configs.log('Finished sub-problem {}-{}, output: {}'.format(
            alignment_ind, subproblem_ind, out_path))
        return out_path

    with tqdm(total=len(queued_paths), **tqdm_styles) as pbar:
        if workers <= 1:
            for path in queued_paths:
                out_paths.append(_run_one(path)); pbar.update(1)
        else:
            from concurrent.futures import ThreadPoolExecutor
            # largest sub-problems first (unless EMMA_MAFFT_ORDER=input), so a big one doesn't run alone at the end;
            # results are collected in the original order either way
            order = list(queued_paths)
            if os.environ.get('EMMA_MAFFT_ORDER', 'largest') == 'largest':
                nseq = {p: sum(1 for l in open(p) if l.startswith('>')) for p in queued_paths}
                order.sort(key=lambda p: -nseq[p])
            with ThreadPoolExecutor(workers) as ex:
                futs = {p: ex.submit(_run_one, p) for p in order}
                for p in queued_paths:
                    out_paths.append(futs[p].result()); pbar.update(1)

'''
src = src[:start] + new + src[end:]
open(path, "w").write(src)
print("patched", path)

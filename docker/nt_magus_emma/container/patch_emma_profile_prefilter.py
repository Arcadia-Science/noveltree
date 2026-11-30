"""Patch EMMA (commit 68be952): optional MMseqs2 profile prefilter for the all-against-all HMM search.

EMMA scores every query against every HMM of its decomposition with `hmmsearch --max` and assigns each query to the
sub-alignment of the HMM with the largest bit-score + log2(HMM size). With EMMA_PREFILTER set, MMseqs2 first searches the
queries against one profile per HMM (built from the same subset alignment as that HMM's hmmbuild input) and only each
query's candidate HMMs are searched with the unchanged `hmmsearch --max` command. Queries without any profile hit are
searched against every HMM. Scores of searched pairs are identical to the full search; pairs outside the candidates are
simply absent, so the assignment is EMMA's rule applied over the candidates.

EMMA_PREFILTER (unset = EMMA's original full search):
  top:K              K best profiles per query, ranked by MMseqs2 bits + log2(HMM size)
  within:D           every profile within D bits of the query's best (same ranking)
  topwithin:K,D      the union of both
  hybrid:D,P         every profile within max(D bits, P x the query's best raw profile score) of the best (length-aware)
EMMA_PREFILTER_SENS  MMseqs2 sensitivity (default 5.7); EMMA_MMSEQS = mmseqs binary (default: mmseqs on PATH)
Usage: python3 patch_emma_profile_prefilter.py /opt/EMMA"""
import os, sys

root = sys.argv[1]
p = os.path.join(root, "src", "algorithm.py"); src = open(p).read()
anchor = "    def search(self, lock, pool):\n"
assert src.count(anchor) == 1, "unexpected EMMA algorithm.py"
new = '''    def search(self, lock, pool):
        if os.environ.get('EMMA_PREFILTER'):
            return self.search_prefiltered(lock, pool)
        return self.search_full(lock, pool)

    def search_prefiltered(self, lock, pool):
        import math as _m
        import shlex as _shlex
        from collections import defaultdict as _dd
        start = time.time()
        rule = os.environ['EMMA_PREFILTER']; sens = os.environ.get('EMMA_PREFILTER_SENS', '5.7')
        mmseqs = _shlex.quote(os.environ.get('EMMA_MMSEQS', 'mmseqs'))
        wd = os.path.join(self.outdir, 'prefilter'); os.makedirs(wd, exist_ok=True)
        # one Stockholm block per HMM from its hmmbuild input; every name carries the HMM label
        labels, nseq, inputs = [], {}, {}
        with open(os.path.join(wd, 'hmms.sto'), 'w') as sto:
            for hp in self.hmmbuild_paths:
                hdir, label = os.path.dirname(hp), hp.split('.')[-1]
                inp = os.path.join(hdir, 'hmmbuild.input.{}.fasta'.format(label))
                aln = Alignment(); aln.read_file_object(inp)
                labels.append(hp); nseq[hp] = len(aln); inputs[label] = hp
                sto.write('# STOCKHOLM 1.0\\n#=GF ID {}\\n'.format(label))
                for name, seq in aln.items():
                    sto.write('{}|{} {}\\n'.format(label, name, seq.upper().replace('.', '-')))
                sto.write('//\\n')
        query = Alignment(); query.read_file_object(Configs.query_path)
        query.write(os.path.join(wd, 'q.fa'), 'FASTA')
        T = Configs.num_cpus
        cmd = ('cd {wd} && {m} convertmsa hmms.sto msadb > log.txt 2>&1 && '
               '{m} msa2profile msadb profdb --match-mode 1 --match-ratio 0.5 --threads {t} >> log.txt 2>&1 && '
               '{m} createdb q.fa qdb >> log.txt 2>&1 && '
               '{m} search qdb profdb res tmp -s {s} --max-seqs 100000 -e 10 --threads {t} >> log.txt 2>&1 && '
               '{m} convertalis qdb profdb res hits.m8 --format-output query,target,bits >> log.txt 2>&1').format(
                   wd=wd, m=mmseqs, t=T, s=sens)
        rc = os.system(cmd)
        assert rc == 0, 'MMseqs2 profile prefilter failed, see {}/log.txt'.format(wd)
        best = _dd(dict); best_raw = _dd(float)
        with open(os.path.join(wd, 'hits.m8')) as f:
            for line in f:
                q, t, bits = line.rstrip('\\n').split('\\t')
                hp = inputs[t.split('|')[0]]
                adj = float(bits) + _m.log2(nseq[hp])
                if adj > best[q].get(hp, -1e18): best[q][hp] = adj
                best_raw[q] = max(best_raw[q], float(bits))
        kind, _, arg = rule.partition(':')
        K = D = P = None
        if kind == 'top': K = int(arg)
        elif kind == 'within': D = float(arg)
        elif kind == 'topwithin': K, D = int(arg.split(',')[0]), float(arg.split(',')[1])
        elif kind == 'hybrid': D, P = float(arg.split(',')[0]), float(arg.split(',')[1])
        else: raise ValueError('EMMA_PREFILTER must be top:K, within:D, topwithin:K,D or hybrid:D,P')
        cands = _dd(list); n_full = 0
        for q in query.keys():
            hq = best.get(q)
            if not hq:
                n_full += 1
                for hp in labels: cands[hp].append(q)
                continue
            ranked = sorted(hq, key=lambda h: -hq[h]); top = hq[ranked[0]]
            keep = set(ranked[:K]) if K else set()
            if D is not None:
                w = max(D, P * best_raw[q]) if P is not None else D
                keep |= {h for h in hq if hq[h] >= top - w}
            for hp in keep: cands[hp].append(q)
        n_pairs = sum(len(v) for v in cands.values())
        Configs.log('Prefilter {} (sensitivity {}): {} of {} query-HMM pairs searched; {} queries without a profile hit '
                    'searched against every HMM'.format(rule, sens, n_pairs, len(query) * len(labels), n_full))
        Configs.runtime('(SearchAlgorithm.search_prefiltered) Time to run the MMseqs2 profile prefilter (s): {}'.format(
            time.time() - start))
        # hmmsearch --max on each HMM's candidate queries, split into chunks so the pool stays busy
        chunk = max(50, int(math.ceil(n_pairs / (8.0 * T))))
        subset_args = []
        for hp in labels:
            qs = sorted(cands.get(hp, []))
            hdir, label = os.path.dirname(hp), hp.split('.')[-1]
            if not qs:   # no query has this HMM as a candidate: an empty result (EMMA expects a results file per HMM)
                with open(os.path.join(hdir, 'hmmsearch.results.{}.fragment_chunk_0'.format(label)), 'w') as f: f.write('{}')
                continue
            for i in range(0, len(qs), chunk):
                path = os.path.join(hdir, 'prefilter_queries.{}.{}.fasta'.format(label, i // chunk))
                with open(path, 'w') as f:
                    for q in qs[i:i + chunk]: f.write('>{}\\n{}\\n'.format(q, query[q].replace('-', '')))
                subset_args.append((hdir, label, hp, path, i // chunk))
        subset_args.sort(key=lambda a: -os.path.getsize(a[3]))   # largest first
        func = partial(subset_frag_chunk_hmmsearch, lock, self.path, self.piped, self.elim, self.filters)
        futures = [pool.submit(func, a) for a in subset_args]
        for future in tqdm(concurrent.futures.as_completed(futures), total=len(subset_args), **tqdm_styles):
            future.result()
        Configs.runtime(' '.join(['(SearchAlgorithm.search) Time to run',
                'all-against-all HMMSearches (s):', str(time.time() - start)]))
        return []

    def search_full(self, lock, pool):
'''
src = src.replace(anchor, new)
open(p, "w").write(src); print("patched", p)

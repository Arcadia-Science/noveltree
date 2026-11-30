"""Patch EMMA (commit 68be952) so a run resumed from a saved working folder gives the same result as an uninterrupted run.

EMMA can resume: it reuses its decomposition and HMM-search results and skips finished MAFFT --add sub-problems. Two things
made a resumed run differ from an uninterrupted one:
  1. writer.py splits each sub-alignment's assigned queries into sub-problems after an unseeded shuffle, in an order that
     also depends on Python's per-process string hashing; a resumed run re-split the queries differently from the run it
     continued, so finished outputs and new sub-problems could overlap or miss queries. Now the names are sorted and
     shuffled with an RNG seeded by the sub-alignment index: still a random partition, but the same one in every run.
  2. aligner.py returned finished outputs before newly computed ones, changing the merge order. Now outputs are returned
     in the order of the sub-problems.
Usage: python3 patch_emma_resume_consistent.py /opt/EMMA"""
import os, sys

root = sys.argv[1]
p = os.path.join(root, "src", "writer.py"); src = open(p).read()
old = "        query_names = list(aln.keys())\n        random.shuffle(query_names)\n"
new = ("        query_names = sorted(aln.keys())\n"
       "        random.Random('emma-split-{}'.format(alignment_ind)).shuffle(query_names)\n")
assert src.count(old) == 1, "unexpected EMMA writer.py"
open(p, "w").write(src.replace(old, new)); print("patched", p)

p = os.path.join(root, "src", "aligner.py"); src = open(p).read()
anchor = "    time_aln = time.time() - start"
assert src.count(anchor) == 1, "unexpected EMMA aligner.py"
fix = ("    _rank = {getSubproblemArguments(outdir, q)[3]: i for i, q in enumerate(query_paths)}\n"
       "    out_paths = sorted(out_paths, key=lambda x: _rank[x])\n")
open(p, "w").write(src.replace(anchor, fix + anchor)); print("patched", p)

#!/usr/bin/env python3
"""Compare two NovelTree output folders, layer by layer.

    compare_runs.py BASE HEAD [--mode exact|noise] [--floor FLOOR.json]
                    [--report report.md] [--json result.json] [--write-floor FLOOR.json]

Every output file is matched by its path and put in a layer (its first two folders,
for example alignments/original or zoogle/protein-pvals). Each pair is then:

  identical    same bytes
  equivalent   same content once order, compression or archive metadata is ignored
  close        a small numeric or topological change that the mode allows
  different    any other change
  only in base / only in head

Content-aware comparisons:
  FASTA        same sequences in any order; alignments also report the total column
               score (TC: share of alignment columns found in both). Trimmed
               alignments whose kept residues differ are scored by matching columns
               as text, and pass in noise mode only if identical runs did the same.
  Newick       same tips; normalized Robinson-Foulds distance (nRF) on unrooted splits,
               whether the root split matches, and branch-length change when the
               topology matches.
  Tables       same rows in any order; otherwise the largest relative change in a
               numeric cell. P-value columns are compared within the sampling error of
               a permutation test with --permutations draws, corrected for how many
               p-values the run compares.
  .gz / .tar   compared by their decompressed contents.

Modes:
  exact   pass only if every file is identical or equivalent, and none are missing.
  noise   also allow close changes. Without --floor the allowance is numeric only
          (--rel-tol and the p-value rule). With --floor, a JSON written by
          --write-floor from two runs of the same code, each layer may also change
          as much as it did between those runs: tree nRF up to the floor's largest,
          alignment TC down to the floor's lowest, and a share of changed files up
          to the floor's share plus three standard errors.

Exit status: 0 pass, 1 fail, 2 bad usage. Inputs are local folders; copy S3 results
down first, for example: aws s3 sync s3://bucket/run/results ./head --exclude 'work/*'
"""

from __future__ import annotations

import argparse
import csv
import gzip
import io
import json
import math
import os
import re
import sys
import tarfile
from collections import Counter, defaultdict
from dataclasses import asdict, dataclass, field
from pathlib import Path
from statistics import NormalDist

# Files whose content is run bookkeeping, not results.
IGNORE_PATTERNS = [
    r"^pipeline_info/",
    r"\.html$",
    r"(^|/)versions\.yml$",
    r"\.log$",
    r"(^|/)Log\.txt$",
    r"\.iqtree$",  # IQ-TREE run reports carry run times and host names
    r"\.ready$",
    r"(^|/)\.command\.",
    r"(^|/)\.exitcode$",
]
# Path parts that change with the run date.
PATH_NORMALIZERS = [
    (re.compile(r"Results_[A-Z][a-z]{2}\d{1,2}(_\d+)?"), "Results_DATE"),
]
FASTA_SUFFIXES = {".fa", ".fasta", ".faa", ".fas", ".aln", ".msa"}
TREE_SUFFIXES = {".newick", ".nwk", ".tree", ".treefile", ".nhx", ".tre"}
TABLE_SUFFIXES = {".tsv", ".csv", ".txt", ".tab"}
PVALUE_COLUMN = re.compile(r"p[._ -]?val|pvalue|p_value", re.IGNORECASE)
# Chance that two runs of the same code fail the p-value rule somewhere in a comparison.
PVALUE_FALSE_ALARM = 1e-3
FAMILY = re.compile(r"OG\d{7}")
MAX_CONTENT_BYTES = 2 * 1024**3


@dataclass
class Result:
    path: str
    layer: str
    family: str | None
    status: str  # identical | equivalent | changed | close | different | only_base | only_head
    kind: str = "bytes"
    detail: str = ""
    metrics: dict = field(default_factory=dict)


# ---------------------------------------------------------------- file discovery


def normalize(rel: str) -> str:
    for pattern, replacement in PATH_NORMALIZERS:
        rel = pattern.sub(replacement, rel)
    return rel


def ignored(rel: str) -> bool:
    return any(re.search(p, rel) for p in IGNORE_PATTERNS)


def list_files(root: Path) -> tuple[dict[str, Path], int]:
    files, skipped = {}, 0
    for dirpath, _, names in os.walk(root, followlinks=True):
        for name in names:
            full = Path(dirpath) / name
            rel = full.relative_to(root).as_posix()
            if ignored(rel):
                skipped += 1
                continue
            files[normalize(rel)] = full
    return files, skipped


def layer_of(rel: str) -> str:
    parts = rel.split("/")
    return "/".join(parts[:2]) if len(parts) > 2 else parts[0]


def family_of(rel: str) -> str | None:
    match = FAMILY.search(rel)
    return match.group(0) if match else None


# ---------------------------------------------------------------- content comparison


def compare_content(name: str, a: bytes, b: bytes) -> tuple[str, str, str, dict]:
    """Return (status, kind, detail, metrics); status is identical, equivalent or changed."""
    if a == b:
        return "identical", "bytes", "", {}
    suffix = Path(name).suffix.lower()
    if suffix == ".gz":
        try:
            inner_a, inner_b = gzip.decompress(a), gzip.decompress(b)
        except OSError as error:
            return "changed", "gzip", f"unreadable gzip: {error}", {}
        status, kind, detail, metrics = compare_content(name[:-3], inner_a, inner_b)
        return ("equivalent" if status == "identical" else status), kind, detail, metrics
    if suffix == ".tar":
        return compare_tar(a, b)
    text_a, text_b = decode(a), decode(b)
    if text_a is None or text_b is None:
        return "changed", "bytes", "binary content differs", {}
    if suffix in FASTA_SUFFIXES:
        return compare_fasta(text_a, text_b)
    if suffix in TREE_SUFFIXES:
        return compare_trees(text_a, text_b)
    if suffix in TABLE_SUFFIXES:
        return compare_tables(text_a, text_b, "," if suffix == ".csv" else "\t")
    if normalize_lines(text_a) == normalize_lines(text_b):
        return "equivalent", "text", "same lines in another order", {}
    return "changed", "text", "text differs", {}


def decode(data: bytes) -> str | None:
    try:
        return data.decode("utf-8")
    except UnicodeDecodeError:
        return None


def normalize_lines(text: str) -> list[str]:
    return sorted(line.rstrip("\r") for line in text.splitlines() if line.strip())


def compare_tar(a: bytes, b: bytes) -> tuple[str, str, str, dict]:
    members_a, members_b = read_tar(a), read_tar(b)
    if members_a is None or members_b is None:
        return "changed", "tar", "unreadable tar", {}
    if set(members_a) != set(members_b):
        missing = sorted(set(members_a) ^ set(members_b))
        return "changed", "tar", f"members differ: {', '.join(missing[:5])}", {}
    worst, details, metrics = "equivalent", [], {}
    for name in sorted(members_a):
        status, _, detail, member_metrics = compare_content(name, members_a[name], members_b[name])
        if status == "changed":
            worst = "changed"
            details.append(f"{name}: {detail}")
            for key, value in member_metrics.items():
                metrics[key] = worst_metric(key, metrics.get(key), value)
    return worst, "tar", "; ".join(details[:5]), metrics


def read_tar(data: bytes) -> dict[str, bytes] | None:
    try:
        with tarfile.open(fileobj=io.BytesIO(data)) as archive:
            return {
                m.name: archive.extractfile(m).read()
                for m in archive.getmembers()
                if m.isfile()
            }
    except tarfile.TarError:
        return None


def worst_metric(key: str, old, new):
    if old is None:
        return new
    return min(old, new) if key == "tc" else max(old, new)


# ---------------------------------------------------------------- FASTA and alignments


def read_fasta(text: str) -> dict[str, str]:
    records, name, chunks = {}, None, []
    for line in text.splitlines():
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            if name is not None:
                records[name] = "".join(chunks)
            name, chunks = line[1:].split()[0] if line[1:].strip() else "", []
        else:
            chunks.append(line)
    if name is not None:
        records[name] = "".join(chunks)
    return records


def same_length(records: dict[str, str]) -> bool:
    return len(records) > 1 and len({len(s) for s in records.values()}) == 1


def has_gaps(records: dict[str, str]) -> bool:
    return any("-" in s for s in records.values())


def alignment_columns(records: dict[str, str]) -> Counter:
    names = sorted(records)
    positions = [0] * len(names)
    columns = Counter()
    for col in range(len(records[names[0]])):
        column = []
        for i, name in enumerate(names):
            char = records[name][col]
            if char in "-.":
                column.append(-1)
            else:
                column.append(positions[i])
                positions[i] += 1
        if any(p >= 0 for p in column):
            columns[tuple(column)] += 1
    return columns


def compare_fasta(text_a: str, text_b: str) -> tuple[str, str, str, dict]:
    a, b = read_fasta(text_a), read_fasta(text_b)
    if a == b:
        return "equivalent", "fasta", "same sequences in another order", {}
    if set(a) != set(b):
        diff = sorted(set(a) ^ set(b))
        return "changed", "fasta", f"{len(diff)} sequence names differ, e.g. {diff[0]}", {"names_differ": len(diff)}
    ungap = lambda s: re.sub(r"[-.]", "", s).upper()  # noqa: E731
    changed_residues = [n for n in a if ungap(a[n]) != ungap(b[n])]
    aligned = same_length(a) and same_length(b) and (has_gaps(a) or has_gaps(b))
    if changed_residues and not aligned:
        return "changed", "fasta", f"{len(changed_residues)} sequences have other residues", {"residues_differ": len(changed_residues)}
    if not aligned:
        return "changed", "fasta", "same residues, different layout", {}
    if changed_residues:
        # Trimmed alignments keep other residues when the alignment under them moved.
        # Score the share of alignment columns (as text, rows in name order) found in both.
        cols_a, cols_b = text_columns(a), text_columns(b)
        metrics = {"residues_differ": len(changed_residues)}
        label = f"{len(changed_residues)} sequences keep other residues; column match"
    else:
        cols_a, cols_b = alignment_columns(a), alignment_columns(b)
        metrics, label = {}, "TC"
    shared = sum((cols_a & cols_b).values())
    tc = min(shared / max(1, sum(cols_a.values())), shared / max(1, sum(cols_b.values())))
    metrics["tc"] = round(tc, 6)
    return "changed", "alignment", f"{label} {tc:.3f}", metrics


def text_columns(records: dict[str, str]) -> Counter:
    rows = [records[name].upper() for name in sorted(records)]
    return Counter("".join(row[col] for row in rows) for col in range(len(rows[0])))


# ---------------------------------------------------------------- Newick trees


class Tree:
    def __init__(self, text: str):
        text = re.sub(r"\[[^\]]*\]", "", text).strip()
        text = text.split(";")[0].strip()
        self.parent, self.children, self.label, self.length = [-1], [[]], [""], [None]
        current, i = 0, 0
        while i < len(text):
            char = text[i]
            if char == "(":
                current = self._add(current)
                i += 1
            elif char == ",":
                current = self._add(self.parent[current])
                i += 1
            elif char == ")":
                current = self.parent[current]
                i += 1
            elif char == ":":
                j = i + 1
                while j < len(text) and text[j] not in ",():;":
                    j += 1
                self.length[current] = float(text[i + 1 : j] or 0)
                i = j
            elif char in "'\"":
                j = text.index(char, i + 1)
                self.label[current] = text[i + 1 : j]
                i = j + 1
            elif char.isspace():
                i += 1
            else:
                j = i
                while j < len(text) and text[j] not in ",():;":
                    j += 1
                self.label[current] = text[i:j].strip()
                i = j
        self.leaves = [n for n, kids in enumerate(self.children) if not kids]
        self.tips = [self.label[n] for n in self.leaves]

    def _add(self, parent: int) -> int:
        self.parent.append(parent)
        self.children.append([])
        self.label.append("")
        self.length.append(None)
        node = len(self.parent) - 1
        self.children[parent].append(node)
        return node

    def masks(self, index: dict[str, int]) -> list[int]:
        masks = [0] * len(self.parent)
        for node in range(len(self.parent) - 1, -1, -1):  # children are created after parents
            if not self.children[node]:
                masks[node] = 1 << index[self.label[node]]
            else:
                masks[node] = 0
                for child in self.children[node]:
                    masks[node] |= masks[child]
        return masks


def tree_summary(tree: Tree, index: dict[str, int]) -> tuple[dict[int, float], set[int], frozenset]:
    masks = tree.masks(index)
    full = (1 << len(index)) - 1
    splits: dict[int, float] = defaultdict(float)
    for node in range(1, len(tree.parent)):
        mask = masks[node]
        canonical = full ^ mask if mask & 1 else mask
        size = bin(canonical).count("1")
        length = tree.length[node] or 0.0
        if 1 < size < len(index) - 1:
            splits[canonical] += length
        else:
            splits[-canonical] += length  # tip edges, kept apart so they count in branch lengths only
    clades = {masks[n] for n in range(1, len(tree.parent)) if tree.children[n]}
    root_split = frozenset(masks[c] for c in tree.children[0])
    return splits, clades, root_split


def compare_trees(text_a: str, text_b: str) -> tuple[str, str, str, dict]:
    """Compare files holding one or more Newick trees, tree by tree."""
    split = lambda text: [t for t in re.sub(r"\[[^\]]*\]", "", text).split(";") if t.strip()]  # noqa: E731
    trees_a, trees_b = split(text_a), split(text_b)
    if len(trees_a) != len(trees_b):
        return "changed", "tree", f"{len(trees_a)} vs {len(trees_b)} trees", {"tips_differ": 1}
    if len(trees_a) == 1:
        return compare_tree_pair(trees_a[0], trees_b[0])
    worst, details, metrics = "equivalent", [], {}
    for i, (x, y) in enumerate(zip(trees_a, trees_b)):
        if x == y:
            continue
        status, _, detail, pair_metrics = compare_tree_pair(x, y)
        if status == "changed":
            worst = "changed"
            details.append(f"tree {i + 1}: {detail}")
            for key, value in pair_metrics.items():
                metrics[key] = min(metrics.get(key, value), value) if key == "root_same" else max(metrics.get(key, value), value)
    return worst, "tree", "; ".join(details[:3]) or "same trees written differently", metrics


def compare_tree_pair(text_a: str, text_b: str) -> tuple[str, str, str, dict]:
    try:
        a, b = Tree(text_a), Tree(text_b)
    except (ValueError, IndexError) as error:
        return "changed", "tree", f"unparsable tree: {error}", {}
    if Counter(a.tips) != Counter(b.tips) or len(set(a.tips)) != len(a.tips):
        return "changed", "tree", "tip sets differ", {"tips_differ": 1}
    index = {name: i for i, name in enumerate(sorted(a.tips))}
    splits_a, clades_a, root_a = tree_summary(a, index)
    splits_b, clades_b, root_b = tree_summary(b, index)
    internal_a = {s for s in splits_a if s > 0}
    internal_b = {s for s in splits_b if s > 0}
    total = len(internal_a) + len(internal_b)
    nrf = len(internal_a ^ internal_b) / total if total else 0.0
    metrics = {"nrf": round(nrf, 6), "root_same": int(root_a == root_b)}
    if nrf == 0:
        tree_length = max(sum(splits_a.values()), sum(splits_b.values()), 1e-12)
        shared = set(splits_a) | set(splits_b)
        metrics["bl_rel"] = round(max(abs(splits_a.get(s, 0) - splits_b.get(s, 0)) for s in shared) / tree_length, 15) if shared else 0.0
        same_labels = sorted(x for x in a.label if x) == sorted(x for x in b.label if x)
        if metrics["bl_rel"] == 0 and root_a == root_b and same_labels:
            return "equivalent", "tree", "same tree written differently", metrics
    detail = f"nRF {nrf:.3f}" + ("" if root_a == root_b else ", root differs")
    if "bl_rel" in metrics:
        detail += f", branch lengths {metrics['bl_rel']:.2e}"
        if metrics["bl_rel"] == 0 and root_a == root_b:
            detail += ", node labels or supports differ"
    return "changed", "tree", detail, metrics


# ---------------------------------------------------------------- tables


def as_number(cell: str) -> float | None:
    try:
        value = float(cell)
    except ValueError:
        return None
    return value if math.isfinite(value) else None


def compare_tables(text_a: str, text_b: str, delimiter: str) -> tuple[str, str, str, dict]:
    rows_a = [r for r in csv.reader(io.StringIO(text_a), delimiter=delimiter) if r]
    rows_b = [r for r in csv.reader(io.StringIO(text_b), delimiter=delimiter) if r]
    if rows_a == rows_b:
        return "equivalent", "table", "same rows", {}
    if not rows_a or not rows_b:
        return "changed", "table", "one table is empty", {}
    header_a, header_b = rows_a[0], rows_b[0]
    body_a, body_b = rows_a[1:], rows_b[1:]
    if header_a == header_b and sorted(body_a) == sorted(body_b):
        return "equivalent", "table", "same rows in another order", {}
    if header_a != header_b or len(body_a) != len(body_b) or {len(r) for r in body_a} != {len(r) for r in body_b}:
        return "changed", "table", f"shape differs ({len(body_a)} vs {len(body_b)} rows)", {"shape_differs": 1}
    pvalue_cols = {i for i, name in enumerate(header_a) if PVALUE_COLUMN.search(name)}

    def key(row):
        return tuple(cell for cell in row if as_number(cell) is None)

    body_a, body_b = sorted(body_a, key=key), sorted(body_b, key=key)
    max_rel, pvalue_pairs = 0.0, []
    for row_a, row_b in zip(body_a, body_b):
        for col, (x, y) in enumerate(zip(row_a, row_b)):
            if x == y:
                continue
            nx, ny = as_number(x), as_number(y)
            if nx is None or ny is None:
                return "changed", "table", f"text cell differs: {x!r} vs {y!r}", {"text_differs": 1}
            if col in pvalue_cols:
                pvalue_pairs.append((nx, ny))
            else:
                max_rel = max(max_rel, abs(nx - ny) / max(abs(nx), abs(ny), 1e-300))
    metrics = {"max_rel": max_rel}
    if pvalue_pairs:
        metrics["pvalue_pairs"] = pvalue_pairs
    return "changed", "table", f"numbers differ, largest relative change {max_rel:.2e}", metrics


def pvalue_z(values: int) -> float:
    """Standard errors allowed for each p-value change when `values` p-values are compared.

    The rule is checked on every p-value in a run, so a fixed allowance per value fails
    identical code more often the more values there are. Splitting PVALUE_FALSE_ALARM across
    them (Bonferroni) keeps the chance that two runs of the same code fail anywhere at about
    PVALUE_FALSE_ALARM. Never below 4, the allowance for a single value.
    """
    if values <= 0:
        return 4.0
    return max(4.0, NormalDist().inv_cdf(1 - PVALUE_FALSE_ALARM / (2 * values)))


def pvalue_ratio(pairs: list[tuple[float, float]], permutations: int, z: float = 4.0) -> float:
    """Largest |p1 - p2| as a share of what two permutation tests could differ by chance."""
    worst = 0.0
    for p1, p2 in pairs:
        p = min(max((p1 + p2) / 2, 0.0), 1.0)
        allowed = z * math.sqrt(2 * p * (1 - p) / permutations) + 2 / permutations
        worst = max(worst, abs(p1 - p2) / allowed)
    return worst


# ---------------------------------------------------------------- run comparison


def compare_dirs(base: Path, head: Path) -> tuple[list[Result], int]:
    files_a, skipped_a = list_files(base)
    files_b, skipped_b = list_files(head)
    results = []
    for rel in sorted(set(files_a) | set(files_b)):
        layer, family = layer_of(rel), family_of(rel)
        if rel not in files_b:
            results.append(Result(rel, layer, family, "only_base"))
            continue
        if rel not in files_a:
            results.append(Result(rel, layer, family, "only_head"))
            continue
        path_a, path_b = files_a[rel], files_b[rel]
        if max(path_a.stat().st_size, path_b.stat().st_size) > MAX_CONTENT_BYTES:
            same = files_equal(path_a, path_b)
            results.append(Result(rel, layer, family, "identical" if same else "changed", "bytes",
                                  "" if same else "large file differs (compared by bytes only)"))
            continue
        status, kind, detail, metrics = compare_content(rel, path_a.read_bytes(), path_b.read_bytes())
        results.append(Result(rel, layer, family, status, kind, detail, metrics))
    return results, skipped_a + skipped_b


def files_equal(a: Path, b: Path, chunk: int = 1 << 24) -> bool:
    if a.stat().st_size != b.stat().st_size:
        return False
    with a.open("rb") as fa, b.open("rb") as fb:
        while True:
            x, y = fa.read(chunk), fb.read(chunk)
            if x != y:
                return False
            if not x:
                return True


def classify(results: list[Result], mode: str, floor: dict, rel_tol: float, permutations: int) -> dict:
    """Set each changed file's status. Returns the p-value allowance used."""
    values = sum(len(r.metrics.get("pvalue_pairs", ())) for r in results if r.status == "changed")
    z = pvalue_z(values)
    for r in results:
        if r.status != "changed":
            continue
        m = r.metrics
        if "pvalue_pairs" in m:
            m["pvalue_ratio"] = round(pvalue_ratio(m.pop("pvalue_pairs"), permutations, z), 4)
        if mode == "exact":
            r.status = "different"
            continue
        limits = floor.get("layers", {}).get(r.layer, {})
        ok = False
        if r.kind == "alignment" and "tc" in m:
            ok = m["tc"] >= limits.get("min_tc", 1.0)
            if m.get("residues_differ") and not limits.get("residue_changes", False):
                ok = False
        elif r.kind == "tree" and "nrf" in m:
            ok = m["nrf"] <= limits.get("max_nrf", 0.0)
            if m["nrf"] == 0 and "bl_rel" in m:
                ok = m["bl_rel"] <= max(limits.get("max_bl_rel", 0.0), rel_tol)
        elif r.kind in ("table", "tar") and "max_rel" in m and not ({"shape_differs", "text_differs"} & set(m)):
            ok = m["max_rel"] <= max(rel_tol, limits.get("max_rel", 0.0)) and m.get("pvalue_ratio", 0) <= 1
        r.status = "close" if ok else "different"
    return {"values": values, "z": round(z, 3)}


def summarize(results: list[Result]) -> dict:
    layers: dict[str, dict] = {}
    for r in results:
        s = layers.setdefault(r.layer, {"files": 0, "identical": 0, "equivalent": 0, "close": 0,
                                        "different": 0, "only_base": 0, "only_head": 0, "changed": 0})
        s["files"] += 1
        s[r.status] = s.get(r.status, 0) + 1
        if r.status not in ("identical", "equivalent"):
            s["changed"] += 1
        m = r.metrics
        if "tc" in m:
            s["min_tc"] = min(s.get("min_tc", 1.0), m["tc"])
            if m.get("residues_differ"):
                s["residue_changes"] = True
        if "nrf" in m:
            s["max_nrf"] = max(s.get("max_nrf", 0.0), m["nrf"])
        if "bl_rel" in m:
            s["max_bl_rel"] = max(s.get("max_bl_rel", 0.0), m["bl_rel"])
        if "max_rel" in m:
            s["max_rel"] = max(s.get("max_rel", 0.0), m["max_rel"])
        if "pvalue_ratio" in m:
            s["max_pvalue_ratio"] = max(s.get("max_pvalue_ratio", 0.0), m["pvalue_ratio"])
    for s in layers.values():
        s["changed_share"] = round(s["changed"] / s["files"], 6) if s["files"] else 0.0
    return layers


def layer_failures(layers: dict, floor: dict, mode: str) -> dict[str, str]:
    failures = {}
    for name, s in layers.items():
        if s["different"] or s["only_base"] or s["only_head"]:
            parts = [f"{s[k]} {label}" for k, label in
                     (("different", "different"), ("only_base", "only in base"), ("only_head", "only in head")) if s[k]]
            failures[name] = ", ".join(parts)
            continue
        if mode == "noise" and floor and s["close"]:
            limit = floor.get("layers", {}).get(name)
            if limit is None:
                continue
            p, n = limit.get("changed_share", 0.0), max(s["files"], 1)
            allowed = p + 3 * math.sqrt(max(p * (1 - p), 0.0) / n) + 1 / n
            if s["changed_share"] > allowed:
                failures[name] = (f"{s['changed']} of {s['files']} files changed ({s['changed_share']:.0%}); "
                                  f"identical runs changed {p:.0%}, allowed up to {allowed:.0%}")
    return failures


def render_report(base: Path, head: Path, mode: str, layers: dict, failures: dict, results: list[Result],
                  skipped: int, floor_path: str | None, pvalues: dict | None = None) -> str:
    verdict = "PASS" if not failures else "FAIL"
    out = [f"# Results check: {verdict}", "",
           f"- Base: `{base}`", f"- Head: `{head}`", f"- Mode: `{mode}`" + (f" with floor `{floor_path}`" if floor_path else ""),
           f"- Files compared: {len(results)}; bookkeeping files skipped: {skipped}"]
    if pvalues and pvalues["values"]:
        out.append(f"- P-values compared: {pvalues['values']:,}, each allowed {pvalues['z']:.2f} standard errors, "
                   f"so two runs of the same code fail about {PVALUE_FALSE_ALARM:.1%} of the time")
    out += ["",
           "| Layer | Files | Identical | Equivalent | Close | Different | Only base | Only head | Notes |",
           "| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |"]
    for name in sorted(layers):
        s = layers[name]
        notes = []
        if "min_tc" in s:
            notes.append(f"min TC {s['min_tc']:.3f}")
        if "max_nrf" in s:
            notes.append(f"max nRF {s['max_nrf']:.3f}")
        if "max_rel" in s and s["max_rel"]:
            notes.append(f"max rel {s['max_rel']:.1e}")
        if "max_pvalue_ratio" in s:
            notes.append(f"p-value change {s['max_pvalue_ratio']:.2f}× allowed")
        mark = " ❌" if name in failures else ""
        out.append(f"| {name}{mark} | {s['files']} | {s['identical']} | {s['equivalent']} | {s['close']} | "
                   f"{s['different']} | {s['only_base']} | {s['only_head']} | {'; '.join(notes)} |")
    if failures:
        out += ["", "## Failures", ""]
        for name in sorted(failures):
            out.append(f"### {name}: {failures[name]}")
            out.append("")
            bad = [r for r in results if r.layer == name and r.status in ("different", "only_base", "only_head", "close")]
            families = sorted({r.family for r in bad if r.family})
            if families:
                shown = ", ".join(families[:60]) + (f" and {len(families) - 60} more" if len(families) > 60 else "")
                out.append(f"Families ({len(families)}): {shown}")
                out.append("")
            for r in bad[:25]:
                out.append(f"- `{r.path}`: {r.status.replace('_', ' ')}{': ' + r.detail if r.detail else ''}")
            if len(bad) > 25:
                out.append(f"- and {len(bad) - 25} more files")
            out.append("")
    return "\n".join(out) + "\n"


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("base", type=Path)
    parser.add_argument("head", type=Path)
    parser.add_argument("--mode", choices=["exact", "noise"], default="exact")
    parser.add_argument("--floor", help="floor JSON from two runs of the same code (noise mode)")
    parser.add_argument("--write-floor", help="write this comparison's per-layer changes as a floor JSON")
    parser.add_argument("--rel-tol", type=float, default=1e-6, help="allowed relative change in numbers (noise mode)")
    parser.add_argument("--permutations", type=int, default=1000,
                        help="permutation draws behind p-value columns (Zoogle uses 1,000 to 10,000; the lower is stricter on noise)")
    parser.add_argument("--report", help="write a Markdown report here")
    parser.add_argument("--json", help="write the full result as JSON here")
    args = parser.parse_args(argv)
    for folder in (args.base, args.head):
        if not folder.is_dir():
            parser.error(f"not a folder: {folder}")
    floor = json.loads(Path(args.floor).read_text()) if args.floor else {}
    if args.floor and args.mode != "noise":
        parser.error("--floor applies to --mode noise")

    results, skipped = compare_dirs(args.base, args.head)
    pvalues = classify(results, args.mode, floor, args.rel_tol, args.permutations)
    layers = summarize(results)
    failures = layer_failures(layers, floor, args.mode)
    report = render_report(args.base, args.head, args.mode, layers, failures, results, skipped, args.floor, pvalues)

    if args.report:
        Path(args.report).write_text(report)
    if args.json:
        Path(args.json).write_text(json.dumps({
            "pass": not failures, "mode": args.mode, "base": str(args.base), "head": str(args.head),
            "layers": layers, "failures": failures, "pvalues": pvalues,
            "results": [asdict(r) for r in results if r.status not in ("identical",)],
        }, indent=1))
    if args.write_floor:
        floor_layers = {}
        for name, s in layers.items():
            floor_layers[name] = {k: s[k] for k in ("files", "changed_share", "min_tc", "residue_changes", "max_nrf", "max_bl_rel", "max_rel") if k in s}
        Path(args.write_floor).write_text(json.dumps({
            "base": str(args.base), "head": str(args.head), "layers": floor_layers}, indent=1, sort_keys=True))
    sys.stdout.write(report)
    return 0 if not failures else 1


if __name__ == "__main__":
    sys.exit(main())

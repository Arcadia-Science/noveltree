#!/usr/bin/env python3
"""
Build a reference chronogram from TimeTree.org divergence times.

Queries TimeTree.org for pairwise divergence times among species,
constructs a UPGMA tree via scipy, and outputs a Newick ultrametric tree.

Species-level queries are attempted first, with genus-level fallback
when species pairs are not found.
"""

import argparse
import csv
import io
import json
import logging
import os
import sys
import threading
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from itertools import combinations
from urllib.error import HTTPError, URLError
from urllib.request import Request, urlopen

import numpy as np
from scipy.cluster.hierarchy import linkage, to_tree

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(message)s",
)
log = logging.getLogger(__name__)

# Rate limit: minimum seconds between NCBI requests
NCBI_RATE_LIMIT = 0.4
# Retry settings
MAX_RETRIES = 3
RETRY_BASE_DELAY = 1.0  # seconds, doubles each retry
# TimeTree API base URL (temple.edu is the actual API host)
TIMETREE_API = "https://timetree.temple.edu/api/pairwise"
# Lock to serialize NCBI Entrez calls (they share a global rate limit)
_ncbi_lock = threading.Lock()


def parse_args():
    parser = argparse.ArgumentParser(
        description="Build a reference chronogram from TimeTree.org"
    )
    parser.add_argument(
        "--species-names",
        required=True,
        help="File with one species per line (Genus_species format)",
    )
    parser.add_argument(
        "--output",
        required=True,
        help="Output Newick file path",
    )
    parser.add_argument(
        "--email",
        required=True,
        help="Email for NCBI Entrez queries",
    )
    parser.add_argument(
        "--workers",
        type=int,
        default=4,
        help="Number of parallel workers for TimeTree queries (default: 4)",
    )
    parser.add_argument(
        "--cache-dir",
        default=".",
        help="Directory for cache files (default: current directory)",
    )
    return parser.parse_args()


def load_cache(path):
    """Load a JSON cache file, returning empty dict if not found."""
    if os.path.exists(path):
        with open(path) as f:
            return json.load(f)
    return {}


def save_cache(data, path):
    """Save data to a JSON cache file."""
    with open(path, "w") as f:
        json.dump(data, f, indent=2)


def taxonomy_request(fetch, **kwargs):
    from Bio import Entrez

    for attempt in range(MAX_RETRIES):
        with _ncbi_lock:
            time.sleep(NCBI_RATE_LIMIT)
            try:
                with fetch(db="taxonomy", **kwargs) as handle:
                    return Entrez.read(handle)
            except Exception as exc:
                if attempt == MAX_RETRIES - 1:
                    raise RuntimeError("NCBI taxonomy service unavailable") from exc
                log.warning("Retrying NCBI taxonomy request: %s", exc)
        time.sleep(RETRY_BASE_DELAY * 2**attempt)


def resolve_species(name, records):
    """Resolve a scientific name or a documented synonym to a single species."""
    def normalized(value):
        return " ".join(value.split()).casefold()

    wanted = normalized(name)
    exact, synonyms = [], []
    for record in records:
        if normalized(record["ScientificName"]) == wanted:
            exact.append(record)
            continue
        other = record.get("OtherNames", {})
        if any(normalized(alias) == wanted for kind in ("Synonym", "GenbankSynonym", "EquivalentName")
               for alias in other.get(kind, [])):
            synonyms.append(record)

    matches = exact or synonyms
    result = dict(submitted=name, status="unresolved", taxid=None)
    if not matches:
        if records:
            result["status"] = "no_scientific_match"
        return result
    species = {}
    for record in matches:
        lineage = [*record.get("LineageEx", []), record]
        ancestor = next((n for n in lineage if n["Rank"] == "species"), None)
        if ancestor is None:
            result["status"] = "ambiguous" if len(matches) > 1 else "wrong_rank"
            return result
        species[ancestor["TaxId"]] = (ancestor, lineage)
    if len(species) != 1:
        result["status"] = "ambiguous"
        return result
    taxon, lineage = next(iter(species.values()))
    genus = next((n for n in lineage if n["Rank"] == "genus"), {})
    return dict(submitted=name, status="scientific_name" if exact else "synonym",
                taxid=taxon["TaxId"], scientific_name=taxon["ScientificName"],
                matched_taxids=sorted(r["TaxId"] for r in matches),
                genus_taxid=genus.get("TaxId"),
                lineage_taxids=[n["TaxId"] for n in lineage[:lineage.index(taxon) + 1]])


def ncbi_taxid_lookup(species_name, email, taxid_cache, cache_path, *, genus=False):
    from Bio import Entrez

    key = ("genus:" if genus else "species-v2:") + species_name
    cached = taxid_cache.get(key)
    if isinstance(cached, dict) and (not cached["taxid"] or "lineage_taxids" in cached):
        return cached
    Entrez.email = email
    field = "Scientific Name" if genus else "All Names"
    term = f'"{species_name}"[{field}]' + (" AND genus[Rank]" if genus else "")
    record = taxonomy_request(Entrez.esearch, term=term, retmax=100)
    ids = record["IdList"]
    count = int(record["Count"])
    if genus:
        result = {"taxid": None}
        if count == 1:
            taxon, = taxonomy_request(Entrez.efetch, id=ids[0], retmode="xml")
            if taxon["TaxId"] != ids[0] or taxon["Rank"] != "genus":
                raise RuntimeError(f"Inconsistent genus record returned for {species_name}")
            result = {"taxid": ids[0], "lineage_taxids": [
                n["TaxId"] for n in [*taxon["LineageEx"], taxon]
            ]}
    elif count != len(ids):
        result = dict(submitted=species_name, status="ambiguous", taxid=None)
    else:
        taxa = taxonomy_request(Entrez.efetch, id=",".join(ids), retmode="xml") if ids else []
        if {t["TaxId"] for t in taxa} != set(ids):
            raise RuntimeError(f"Incomplete taxonomy records returned for {species_name}")
        result = resolve_species(species_name, taxa)
    taxid_cache[key] = result
    save_cache(taxid_cache, cache_path)
    return result


def query_timetree(taxid_a, taxid_b):
    """
    Query TimeTree API for pairwise divergence time.

    The default (no suffix) endpoint returns a CSV with columns:
      taxon_a_id,taxon_b_id,scientific_name_a,scientific_name_b,
      all_total,precomputed_age,precomputed_ci_low,precomputed_ci_high,adjusted_age

    Retries with exponential backoff on transient HTTP errors.
    Returns the age in Mya and both IDs returned by TimeTree, or None for a missing estimate.
    """
    url = f"{TIMETREE_API}/{taxid_a}/{taxid_b}"
    for attempt in range(MAX_RETRIES):
        req = Request(url)
        try:
            with urlopen(req, timeout=30) as resp:
                text = resp.read().decode().strip()
                if not text:
                    return None
                if text.startswith("{"):
                    error = json.loads(text)
                    if error.get("type") == "SearchTaxaException" and "no molecular data" in error.get("message", "").lower():
                        return None
                    raise ValueError(f"Unexpected TimeTree response: {error}")
                reader = csv.DictReader(io.StringIO(text))
                if not {"precomputed_age", "taxon_a_id", "taxon_b_id"}.issubset(reader.fieldnames or []):
                    raise ValueError("Unrecognized TimeTree pairwise response")
                row = next(reader, None)
                if not row or not row["precomputed_age"].strip():
                    return None
                age = float(row["precomputed_age"])
                if not np.isfinite(age) or age <= 0:
                    raise ValueError(f"Invalid TimeTree age {age!r}")
                returned = [row["taxon_a_id"], row["taxon_b_id"]]
                return {"age_mya": age, "returned_taxids": returned}
        except HTTPError as e:
            if e.code in (429, 500, 502, 503, 504) and attempt < MAX_RETRIES - 1:
                delay = RETRY_BASE_DELAY * (2 ** attempt)
                log.debug(
                    "TimeTree HTTP %d for %s vs %s, retrying in %.1fs...",
                    e.code, taxid_a, taxid_b, delay,
                )
                time.sleep(delay)
                continue
            if e.code == 404:
                return None
            raise
        except (URLError, ValueError, ConnectionError, TimeoutError) as e:
            if attempt < MAX_RETRIES - 1:
                delay = RETRY_BASE_DELAY * (2 ** attempt)
                log.debug(
                    "TimeTree error for %s vs %s: %s, retrying in %.1fs...",
                    taxid_a, taxid_b, e, delay,
                )
                time.sleep(delay)
                continue
            raise
    return None


def query_timetree_pair(sp_a, sp_b, taxid_map, genus_taxid_map, lineages, records):
    sp_a, sp_b = sorted((sp_a, sp_b))
    key = f"{sp_a}|{sp_b}"
    if taxid_map.get(sp_a) and taxid_map[sp_a] == taxid_map.get(sp_b):
        return key, {"source": "unavailable", "taxids": [], "age_mya": None}
    for source, ids in (
        ("species", [taxid_map.get(name) for name in (sp_a, sp_b)]),
        ("genus", [genus_taxid_map.get(name) for name in (sp_a, sp_b)]),
    ):
        if not all(ids) or ids[0] == ids[1]:
            continue
        previous = records.get(key, {})
        if previous.get("source") == source and previous.get("taxids") == ids and previous.get("returned_taxids"):
            estimate = previous
        else:
            estimate = query_timetree(*ids)
        if estimate is not None:
            returned = estimate["returned_taxids"]
            # TimeTree can reverse the two endpoints. A shared ancestor on either
            # side, or two identical endpoints, cannot distinguish these taxa.
            if returned[0] == returned[1] or any(
                tid in lineages[sp_a] and tid in lineages[sp_b] for tid in returned
            ):
                return key, {"source": "unavailable", "query_level": source, "taxids": ids,
                             "returned_taxids": returned, "age_mya": None,
                             "reason": "overlapping_returned_taxa"}
            return key, {"source": source, "taxids": ids, **estimate}
    return key, {"source": "unavailable", "taxids": [], "age_mya": None}


def build_distance_matrix(species_list, pair_times):
    """
    Build a complete distance matrix, dropping species with most missing pairs
    until all remaining pairs have values.

    Parameters
    ----------
    species_list : list of str
        Species names.
    pair_times : dict
        Mapping of "sp_a|sp_b" -> divergence_time.

    Returns
    -------
    tuple
        (remaining_species, distance_matrix as np.ndarray, dropped_species)
    """
    remaining = list(species_list)
    dropped = []

    while True:
        n = len(remaining)
        if n < 4:
            log.error(
                "Fewer than 4 species remain (%d) after dropping species with "
                "missing pairwise times. Cannot build chronogram.", n
            )
            sys.exit(1)

        # Count missing pairs per species
        missing_counts = {sp: 0 for sp in remaining}
        has_missing = False
        for i, sp_a in enumerate(remaining):
            for j in range(i + 1, n):
                sp_b = remaining[j]
                key = f"{sp_a}|{sp_b}"
                rkey = f"{sp_b}|{sp_a}"
                val = pair_times.get(key, pair_times.get(rkey))
                if val is None:
                    missing_counts[sp_a] += 1
                    missing_counts[sp_b] += 1
                    has_missing = True

        if not has_missing:
            break

        # Drop species with most missing pairs
        worst = max(missing_counts, key=missing_counts.get)
        log.info(
            "Dropping '%s' (%d missing pairs) to complete distance matrix",
            worst, missing_counts[worst],
        )
        remaining.remove(worst)
        dropped.append(worst)

    # Build the complete matrix
    n = len(remaining)
    dist_matrix = np.zeros((n, n))
    for i in range(n):
        for j in range(i + 1, n):
            sp_a, sp_b = remaining[i], remaining[j]
            key = f"{sp_a}|{sp_b}"
            rkey = f"{sp_b}|{sp_a}"
            val = pair_times.get(key, pair_times.get(rkey))
            dist_matrix[i, j] = val
            dist_matrix[j, i] = val

    return remaining, dist_matrix, dropped


def linkage_to_newick(Z, labels):
    """
    Convert scipy linkage matrix to Newick string.

    Branch lengths are set so that node heights equal divergence times (Mya).
    Since UPGMA halves distances, we multiply by 2.

    Parameters
    ----------
    Z : np.ndarray
        Linkage matrix from scipy.cluster.hierarchy.linkage.
    labels : list of str
        Tip labels corresponding to original observations.

    Returns
    -------
    str
        Newick string with branch lengths.
    """
    tree_root = to_tree(Z)

    def _to_newick(node, parent_height=None):
        # UPGMA distances are halved, so node height = dist / 2
        # We multiply by 2 so heights represent actual Mya
        height = node.dist  # already the UPGMA merge height

        if node.is_leaf():
            label = labels[node.id]
            bl = parent_height - 0.0 if parent_height is not None else 0.0
            return f"{label}:{bl:.6f}"

        left = _to_newick(node.get_left(), height)
        right = _to_newick(node.get_right(), height)

        if parent_height is not None:
            bl = parent_height - height
            return f"({left},{right}):{bl:.6f}"
        else:
            return f"({left},{right})"

    return _to_newick(tree_root) + ";"


def main():
    args = parse_args()

    # Read species names
    with open(args.species_names) as f:
        raw_names = [line.strip() for line in f if line.strip()]

    # Normalize: convert hyphens to underscores, then to spaces for API queries
    species_names = [name.replace("-", " ").replace("_", " ") for name in raw_names]
    # Keep mapping back to underscore format for output
    underscore_names = [name.replace(" ", "_") for name in species_names]

    log.info("Loaded %d species", len(species_names))
    if len(species_names) < 4:
        log.error("Need at least 4 species to build a chronogram, got %d", len(species_names))
        sys.exit(1)

    # Setup cache paths
    taxid_cache_path = os.path.join(args.cache_dir, "taxid_cache.json")
    timetree_cache_path = os.path.join(args.cache_dir, "timetree_cache.json")

    taxid_cache = load_cache(taxid_cache_path)
    queries_path = os.path.join(args.cache_dir, "timetree_queries.json")
    prior_queries = load_cache(queries_path)
    queries = {}

    # Step 1: NCBI taxid lookup for all species
    log.info("Looking up NCBI taxonomy IDs...")
    taxid_map = {}
    genus_taxid_map = {}
    lineages = {}
    for sp in species_names:
        match = ncbi_taxid_lookup(sp, args.email, taxid_cache, taxid_cache_path)
        if match["taxid"]:
            taxid_map[sp] = match["taxid"]
            genus_taxid_map[sp] = match.get("genus_taxid")
            lineages[sp] = set(match["lineage_taxids"])
        elif match["status"] == "unresolved" and len(sp.split()) >= 2:
            # A named genus can still support comparisons between genera.
            genus = ncbi_taxid_lookup(
                sp.split()[0], args.email, taxid_cache, taxid_cache_path, genus=True
            )
            if genus["taxid"]:
                genus_taxid_map[sp] = genus["taxid"]
                lineages[sp] = set(genus["lineage_taxids"])
    log.info("Resolved %d/%d names to species", len(taxid_map), len(species_names))

    # Step 3: Query TimeTree for all pairwise combinations
    pairs = list(combinations(species_names, 2))
    log.info("Querying TimeTree.org for %d pairwise divergence times...", len(pairs))

    def _query_pair(pair):
        return query_timetree_pair(
            pair[0], pair[1], taxid_map, genus_taxid_map, lineages,
            prior_queries,
        )

    found = 0
    missing = 0
    with ThreadPoolExecutor(max_workers=args.workers) as executor:
        futures = {executor.submit(_query_pair, p): p for p in pairs}
        for future in as_completed(futures):
            key, record = future.result()
            queries[key] = record
            if record["age_mya"] is not None:
                found += 1
            else:
                missing += 1

    # Save caches
    timetree_cache = {key: record["age_mya"] for key, record in queries.items()}
    save_cache(queries, queries_path)
    save_cache(timetree_cache, timetree_cache_path)
    save_cache(taxid_cache, taxid_cache_path)

    log.info("TimeTree results: %d found, %d missing", found, missing)

    # Step 3: Build distance matrix with greedy drop
    remaining_species, dist_matrix, dropped = build_distance_matrix(
        species_names, timetree_cache
    )
    log.info(
        "%d species retained, %d dropped", len(remaining_species), len(dropped)
    )

    # Map remaining species back to underscore format
    sp_to_underscore = dict(zip(species_names, underscore_names))
    remaining_underscore = [sp_to_underscore[sp] for sp in remaining_species]

    # Step 4: UPGMA via scipy
    # Convert full distance matrix to condensed form for scipy
    n = len(remaining_species)
    condensed = []
    for i in range(n):
        for j in range(i + 1, n):
            condensed.append(dist_matrix[i, j])
    condensed = np.array(condensed)

    Z = linkage(condensed, method="average")

    # Convert to Newick
    newick = linkage_to_newick(Z, remaining_underscore)

    # Write output
    with open(args.output, "w") as f:
        f.write(newick + "\n")
    log.info("Wrote chronogram to %s", args.output)

    # Write dropped species file
    dropped_path = os.path.join(args.cache_dir, "dropped_species.txt")
    dropped_underscore = [sp_to_underscore[sp] for sp in dropped]
    with open(dropped_path, "w") as f:
        if dropped_underscore:
            for sp in dropped_underscore:
                f.write(sp + "\n")
        else:
            f.write("# No species were dropped\n")
    log.info("Wrote dropped species list to %s", dropped_path)


if __name__ == "__main__":
    main()

# mypy: ignore-errors
# The script as it was run for the A34 proof, its three paths made arguments; not typed.
"""For each 1000 Genomes sample whose call moved, read its genotypes straight from the VCF
(not through eveHap's scorer) and check them against the tree's defining mutations on the
branches between the old call and the new one (TASKS.md A34).

    python handcheck.py VCF OLD_CALLS.tsv NEW_CALLS.tsv > handcheck.tsv

The two call files are ``evehap classify`` TSV output for the VCF on the rcrs tree, before
and after the change. The last line printed counts the verdicts.
"""

import csv
import sys
import warnings
from collections import Counter

import pysam

from evehap.core.phylotree import Phylotree
from evehap.resources import TREE_TYPES

VCF, OLD_CALLS, NEW_CALLS = sys.argv[1:4]
old = {r["sample_id"]: r for r in csv.DictReader(open(OLD_CALLS), delimiter="\t")}
new = {r["sample_id"]: r for r in csv.DictReader(open(NEW_CALLS), delimiter="\t")}
moved = [s for s in old if old[s]["haplogroup"] != new[s]["haplogroup"]]
with warnings.catch_warnings():
    warnings.simplefilter("ignore")
    tree = Phylotree.load(str(TREE_TYPES["rcrs"]["tree"]), str(TREE_TYPES["rcrs"]["weights"]))

subs = {s: {} for s in moved}  # pos -> alt base
dels = {s: set() for s in moved}  # deleted positions
ins = {s: set() for s in moved}  # anchor positions with an insertion
vcf = pysam.VariantFile(VCF)
vcf.subset_samples(moved)
for rec in vcf:
    for s in moved:
        for a in rec.samples[s].allele_indices or ():
            if not a:
                continue
            ref, alt = rec.ref, rec.alleles[a]
            if len(ref) == len(alt):
                for i, (x, y) in enumerate(zip(ref, alt, strict=True)):
                    if x != y:
                        subs[s][rec.pos + i] = y
            elif len(ref) > len(alt):
                dels[s].update(range(rec.pos + len(alt), rec.pos + len(ref)))
            else:
                ins[s].add(rec.pos + len(ref) - 1)


def carried(s, m):
    if m.kind == "substitution":
        if m.is_backmutation:
            return m.position not in subs[s] or subs[s][m.position] == m.derived
        return subs[s].get(m.position) == m.derived
    if m.kind == "deletion":
        span = range(m.position, (m.end or m.position) + 1)
        return all(p in dels[s] for p in span) != m.is_backmutation
    if m.kind == "insertion":
        near = any(abs(p - m.position) <= 6 for p in ins[s])
        return near != m.is_backmutation
    return None


def label(m):
    tail = f"-{m.end}d" if m.kind == "deletion" and m.end else ("d" if m.kind == "deletion" else "")
    idx = f".{m.insertion_index}" if m.kind == "insertion" else ""
    return f"{m.position}{idx}{tail or m.derived}{'!' if m.is_backmutation else ''}"


verdicts = Counter()
print("sample\told\tnew\tsubstitutions carried\tindels lacked\tsubstitutions lacked\tverdict")
for s in sorted(moved, key=lambda x: (new[x]["haplogroup"], x)):
    a, b = tree.get_haplogroup(old[s]["haplogroup"]), tree.get_haplogroup(new[s]["haplogroup"])
    path = b.get_path_from_root()
    assert a in path, (s, "old call is not an ancestor of the new")
    steps = path[path.index(a) + 1 :]
    have, lack_sub, lack_indel, unscored = [], [], [], 0
    for node in steps:
        for m in node.defining_mutations:
            c = carried(s, m)
            if c is None:
                unscored += 1
            elif c:
                have.append(label(m))
            elif m.kind == "substitution":
                lack_sub.append(label(m))
            else:
                lack_indel.append(label(m))
    n_sub = sum(1 for x in have if not x.endswith("d") and "." not in x) + len(lack_sub)
    k_sub = n_sub - len(lack_sub)
    verdict = (
        "all substitutions" if not lack_sub and k_sub else ("none" if not k_sub else "partial")
    )
    verdicts[verdict] += 1
    print(
        f"{s}\t{a.haplogroup}\t{b.haplogroup}\t{k_sub}/{n_sub}: {' '.join(have)}\t"
        f"{' '.join(lack_indel) or '-'}\t{' '.join(lack_sub) or '-'}\t{verdict}"
    )
print(dict(verdicts))

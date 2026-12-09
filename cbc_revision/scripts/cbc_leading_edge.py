#!/usr/bin/env python3

import argparse
import csv
import math
import random
from collections import Counter, defaultdict
from itertools import combinations
from pathlib import Path
from statistics import mean, median


def read_tsv(path):
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def write_tsv(path, rows):
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def genes(value):
    return set(value.split(";")) - {"", "NA"}


def join(items):
    return ";".join(sorted(items))


def load_contexts(enrichment, coverage):
    backgrounds = {(r["contrast"], r["pathway"]): r for r in read_tsv(coverage)}
    contexts = []
    for row in read_tsv(enrichment):
        if row["scenario"] != "harmonized" or row["program"] not in {"MTORC1", "UPR"}:
            continue
        base = backgrounds[(row["contrast"], row["pathway"])]
        measurable = genes(base["measured_pathway_genes"])
        leading = genes(row["leading_edge"])
        if (int(row["n_genes"]) != int(base["n_ranked_genes"])
                or int(row["set_genes"]) != int(base["n_measured_pathway_genes"])
                or len(measurable) != int(row["set_genes"]) or not leading or not leading <= measurable):
            raise ValueError(f"Ranked genes or leading edge disagree with the harmonized run in {row['contrast']} {row['program']}")
        nes = float(row["NES"])
        if not math.isfinite(nes) or not nes:
            raise ValueError("Enrichment direction must be positive or negative")
        contexts.append(dict(stage=row["stage"], dataset=row["dataset"], tier=row["tier"], contrast=row["contrast"],
                             program=row["program"], direction="positive" if nes > 0 else "negative",
                             NES=nes, FDR_Hallmark=float(row["FDR_Hallmark"]), measured=measurable, leading=leading))
    keys = {(r["contrast"], r["program"]) for r in contexts}
    if len(contexts) != 40 or len(keys) != 40 or len(backgrounds) != 40:
        raise ValueError("Expected two pathways in each of the 20 formal contexts")
    return contexts


def collapse_datasets(contexts):
    grouped = defaultdict(list)
    for row in contexts:
        grouped[(row["stage"], row["program"], row["direction"], row["dataset"])].append(row)
    groups = defaultdict(list)
    for (stage, program, direction, dataset), rows in sorted(grouped.items()):
        groups[(stage, program, direction)].append(dict(
            stage=stage, program=program, direction=direction, dataset=dataset, tier=rows[0]["tier"],
            contexts={r["contrast"] for r in rows}, measured=set.union(*(r["measured"] for r in rows)),
            leading=set.union(*(r["leading"] for r in rows)),
            leading_fdr={g for r in rows if r["FDR_Hallmark"] < 0.05 for g in r["leading"]},
        ))
    return groups


def pair_overlap(stage, program, direction, a, b):
    measurable = a["measured"] & b["measured"]
    first = a["leading"] & measurable
    second = b["leading"] & measurable
    shared = first & second
    return dict(stage=stage, program=program, direction=direction, dataset_1=a["dataset"], dataset_2=b["dataset"],
                n_genes_measured_in_both=len(measurable), n_leading_edge_1_in_shared_background=len(first),
                n_leading_edge_2_in_shared_background=len(second), n_shared_leading_edge=len(shared),
                Jaccard_shared_background=len(shared) / len(first | second) if first or second else "NA",
                shared_leading_edge=join(shared))


def pair_count(counts):
    return sum(n * (n - 1) // 2 for n in counts.values())


def random_pair_counts(datasets, iterations, seed):
    rng = random.Random(seed)
    backgrounds = [(sorted(r["measured"]), len(r["leading"])) for r in datasets]
    null = []
    for _ in range(iterations):
        tally = Counter()
        for universe, size in backgrounds:
            tally.update(rng.sample(universe, size))
        null.append(pair_count(tally))
    return null


def entry_frequencies(groups):
    result = []
    for (stage, program, direction), datasets in sorted(groups.items()):
        for gene in sorted(set.union(*(r["measured"] for r in datasets))):
            eligible = {r["dataset"] for r in datasets if gene in r["measured"]}
            members = {r["dataset"] for r in datasets if gene in r["leading"]}
            significant = {r["dataset"] for r in datasets if gene in r["leading_fdr"]}
            result.append(dict(stage=stage, program=program, direction=direction, gene=gene,
                n_datasets_in_direction=len(datasets), n_measurable=len(eligible), n_leading_edge=len(members),
                leading_edge_fraction=len(members) / len(eligible), n_leading_edge_at_context_FDR_lt_0_05=len(significant),
                measurable_datasets=join(eligible), leading_edge_datasets=join(members), leading_edge_FDR_lt_0_05_datasets=join(significant)))
    return sorted(result, key=lambda r: (r["stage"], r["program"], r["direction"], -r["n_leading_edge"], -r["n_measurable"], r["gene"]))


def summarize(groups):
    summaries = []
    pairs = []
    permutations = 10000
    seed = 20261208
    for (stage, program, direction), datasets in sorted(groups.items()):
        subsets = list(combinations(datasets, 2))
        overlap = [pair_overlap(stage, program, direction, a, b) for a, b in subsets]
        pairs.extend(overlap)
        combined = Counter(g for r in datasets for g in r["leading"])
        if not combined:
            raise ValueError("Empty leading-edge collection")
        observed = pair_count(combined)
        null_expected = sum(len(a["measured"] & b["measured"]) * (len(a["leading"]) / len(a["measured"]))
                            * (len(b["leading"]) / len(b["measured"])) for a, b in subsets)
        test_overlap = stage == "external" and direction == "positive"
        null = random_pair_counts(datasets, permutations, seed) if test_overlap else []
        similarities = [r["Jaccard_shared_background"] for r in overlap if r["Jaccard_shared_background"] != "NA"]
        summaries.append(dict(stage=stage, program=program, direction=direction, n_datasets=len(datasets),
            n_dataset_pairs=len(overlap), min_leading_edge_genes=min(len(r["leading"]) for r in datasets),
            max_leading_edge_genes=max(len(r["leading"]) for r in datasets), n_unique_leading_edge_genes=len(combined),
            n_genes_in_at_least_two_datasets=sum(x >= 2 for x in combined.values()),
            n_genes_in_all_datasets=sum(x == len(datasets) for x in combined.values()) if subsets else "NA",
            max_gene_dataset_count=max(combined.values()), median_pair_Jaccard=median(similarities) if similarities else "NA",
            observed_total_pair_shared_genes=observed, expected_total_pair_shared_genes=null_expected,
            observed_expected_ratio=observed / null_expected if null_expected else "NA",
            n_random_sets=permutations if null else 0, seed=seed if null else "NA",
            random_set_mean=mean(null) if null else "NA", P_overlap=(1 + sum(k >= observed for k in null)) / (permutations + 1) if null else "NA",
            P_Holm_two_positive_external_programs="NA"))
    local = sorted([r for r in summaries if r["n_random_sets"]], key=lambda r: r["P_overlap"])
    if len(local) != 2:
        raise ValueError("Expected both external positive-enrichment programs")
    running = 0
    for i, row in enumerate(local):
        running = max(running, (len(local) - i) * row["P_overlap"])
        row["P_Holm_two_positive_external_programs"] = min(1, running)
    return summaries, pairs


def cross_stage(frequencies):
    lookup = {(r["stage"], r["program"], r["direction"], r["gene"]): r for r in frequencies}
    result = []
    for row in frequencies:
        if row["stage"] != "external" or row["direction"] != "positive" or not row["n_leading_edge"]:
            continue
        program, gene = row["program"], row["gene"]
        prior = lookup.get(("discovery", program, "positive", gene))
        if prior is None:
            prior = dict(n_measurable=0, n_leading_edge=0, n_leading_edge_at_context_FDR_lt_0_05=0, leading_edge_datasets="")
        result.append(dict(program=program, gene=gene,
            external_positive_measurable=row["n_measurable"], external_positive_leading_edge=row["n_leading_edge"],
            external_significant_positive_leading_edge=row["n_leading_edge_at_context_FDR_lt_0_05"],
            discovery_positive_measurable=prior["n_measurable"], discovery_positive_leading_edge=prior["n_leading_edge"],
            discovery_significant_positive_leading_edge=prior["n_leading_edge_at_context_FDR_lt_0_05"],
            external_leading_edge_datasets=row["leading_edge_datasets"], discovery_leading_edge_datasets=prior["leading_edge_datasets"]))
    return sorted(result, key=lambda r: (r["program"], -r["external_positive_leading_edge"],
                                         -r["discovery_positive_leading_edge"], -r["external_positive_measurable"], r["gene"]))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("enrichment", type=Path)
    parser.add_argument("coverage", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    contexts = load_contexts(args.enrichment, args.coverage)
    groups = collapse_datasets(contexts)
    summary, pairs = summarize(groups)
    frequency = entry_frequencies(groups)
    args.output.mkdir(parents=True, exist_ok=True)
    write_tsv(args.output / "情境层基因清单.tsv", [dict(r, n_measured=len(r["measured"]), n_leading_edge=len(r["leading"]),
             measured=join(r["measured"]), leading=join(r["leading"])) for r in contexts])
    write_tsv(args.output / "数据集层基因清单.tsv", [dict(r, n_measured=len(r["measured"]), n_leading_edge=len(r["leading"]),
             contexts=join(r["contexts"]), measured=join(r["measured"]), leading=join(r["leading"]),
             leading_fdr=join(r["leading_fdr"])) for rows in groups.values() for r in rows])
    write_tsv(args.output / "基因出现频率.tsv", frequency)
    write_tsv(args.output / "跨阶段正向贡献基因.tsv", cross_stage(frequency))
    write_tsv(args.output / "数据集两两重叠.tsv", pairs)
    write_tsv(args.output / "重叠分析汇总.tsv", summary)


if __name__ == "__main__":
    main()

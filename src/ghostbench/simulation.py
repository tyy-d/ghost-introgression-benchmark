"""Simulations with migration-record ancestry labels, isolated from detector input."""

from pathlib import Path

import msprime
import numpy as np
import pandas as pd

from .io import vcf_position, write_json


def simulate(config, seed, length=None, fraction=None):
    from .biology import demography

    population_history = demography(config, fraction)
    ancestry = msprime.sim_ancestry(
        samples={"target": config["target_diploids"], "reference": config["reference_diploids"]},
        demography=population_history, sequence_length=length or config["sequence_length"],
        recombination_rate=config["recombination_rate"], random_seed=int(seed),
        record_migrations=True,
    )
    return msprime.sim_mutations(
        ancestry, rate=config["mutation_rate"], random_seed=int(seed) + 1,
        model=msprime.JC69() if config.get("mutation_model") == "JC69" else msprime.MatrixMutationModel(
            alleles=["A", "G"], root_distribution=[1.0, 0.0],
            transition_matrix=[[0.0, 1.0], [1.0, 0.0]],
        ),
    )


def donor_intervals(ts, admixture_time, target_nodes, donor_population=2):
    """Identify descendants of each target-to-donor pulse migration.

    A migration node can be an ancestor of several sampled haplotypes. Traverse
    every overlapping marginal tree rather than assigning ancestry only to tips.
    Merge overlapping pieces so each base is counted at most once.
    """
    intervals = {int(node): [] for node in target_nodes}
    for migration in ts.migrations():
        if migration.dest != donor_population or not np.isclose(migration.time, admixture_time):
            continue
        for tree in ts.trees():
            left = max(tree.interval.left, migration.left)
            right = min(tree.interval.right, migration.right)
            if right <= left:
                continue
            for node in target_nodes:
                if tree.is_descendant(int(node), migration.node):
                    intervals[int(node)].append((int(left), int(right)))
    merged = {}
    for node, pieces in intervals.items():
        result = []
        for left, right in sorted(pieces):
            if result and left <= result[-1][1]:
                result[-1] = (result[-1][0], max(result[-1][1], right))
            else:
                result.append((left, right))
        merged[node] = result
    return merged


def sample_metadata(ts, target_count):
    rows = []
    for index, node in enumerate(ts.samples()):
        population = "target" if index < target_count * 2 else "reference"
        rows.append({"node": int(node), "haplotype": f"h{index}",
                     "individual": f"sample{index // 2}", "phase": index % 2,
                     "population": population})
    return pd.DataFrame(rows)


def export_vcf(ts, path):
    names = [f"sample{i}" for i in range(ts.num_individuals)]
    with Path(path).open("w") as stream:
        ts.write_vcf(stream, contig_id="1", individual_names=names,
                     position_transform=lambda positions: np.array([vcf_position(p) for p in positions]))


def generate(config, output):
    output = Path(output)
    inputs, truth = output / "inputs", output / "truth"
    inputs.mkdir(parents=True, exist_ok=True)
    truth.mkdir(parents=True, exist_ok=True)
    ts = simulate(config, config["seed"])
    ts, excluded = inference_sites(ts)
    metadata = sample_metadata(ts, config["target_diploids"])
    metadata.to_csv(inputs / "samples.tsv", sep="\t", index=False)
    export_vcf(ts, inputs / "sequences.vcf")
    # True ARGs and migration labels are never stored alongside inference inputs.
    ts.dump(truth / "ancestry.trees")
    targets = metadata.query("population == 'target'")
    intervals = donor_intervals(ts, config["admixture_time"], targets.node)
    rows = [{"haplotype": f"h{node}", "start": left, "end": right}
            for node, pieces in intervals.items() for left, right in pieces]
    pd.DataFrame(rows, columns=["haplotype", "start", "end"]).to_csv(
        truth / "ancestry.tsv", sep="\t", index=False
    )
    callable_intervals(excluded, int(ts.sequence_length)).to_csv(inputs / "callable.tsv", sep="\t", index=False)
    if config.get("demographic_model"):
        from .biology import backbone
        write_json(output / "biology.json", backbone() | {"extension": "Hypothetical donor and symmetric target/reference descendants"})
    write_json(output / "site_filter.json", {"excluded_positions": excluded, "excluded_bases": len(excluded),
        "policy": "Biallelic SNPs containing the known ancestral allele; zero-based excluded sites"})
    write_json(output / "config.json", config)
    return ts


def inference_sites(ts):
    """Keep ancestral-oriented biallelic SNPs; remove unsupported bases from scoring."""
    remove, excluded = [], []
    for variant in ts.variants():
        states = set(variant.alleles[index] for index in np.unique(variant.genotypes))
        if len(variant.alleles) != 2 or len(states) != 2 or variant.site.ancestral_state not in states:
            remove.append(variant.site.id)
            excluded.append(int(variant.site.position))
    return ts.delete_sites(remove), excluded


def callable_intervals(excluded, length):
    rows, cursor = [], 0
    for position in sorted(set(excluded)):
        if cursor < position:
            rows.append({"chromosome": "1", "start": cursor, "end": position})
        cursor = position+1
    if cursor < length:
        rows.append({"chromosome": "1", "start": cursor, "end": length})
    return pd.DataFrame(rows, columns=["chromosome", "start", "end"])

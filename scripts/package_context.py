"""Publish processed context results and verify their shared aggregation.

Raw genotypes, genealogies, models and compiled binaries remain local. This
script never reruns inference or changes the frozen research protocol.
"""

import argparse
import json
import shutil
from pathlib import Path

import pandas as pd

from ghostbench.context_analysis import summarize_context
from ghostbench.context_launch import validate_frozen_execution
from ghostbench.figures import pack_view
from ghostbench.io import write_json
from ghostbench.study import Budget


def package(root: Path, destination: Path, model: Path, expected_parents=40):
    validate_frozen_execution(root, model)
    bundle = destination / "explorer-results"
    bundle.mkdir(parents=True, exist_ok=True)
    pairs = sorted((root / "pairs/test").glob("*/*/pair.json"))
    if len(pairs) != expected_parents:
        raise ValueError("The final deliverable requires all planned independent test parents")
    for control in pairs:
        relative = control.parent.relative_to(root)
        for context in ["short", "long"]:
            pack_view(control.parent / context, bundle / relative / context)
        shutil.copy2(control, bundle / relative / "pair.json")

    for name in ["protocol.json", "frozen_thresholds.json", "budget.json",
                 "budget_carryover.json", "scientific_budget.json", "reproduction.json",
                 "audit/audit.json", "audit/sensitivity.tsv", "audit/focal_features.json", "audit/reuse.json",
                 "singer/summary.json", "singer/sanitizer-reproduction/native.log"]:
        if not (root / name).exists():
            continue
        for target in [bundle / name, destination / "evidence" / name]:
            target.parent.mkdir(parents=True, exist_ok=True)
            # Keep diagnostic log evidence explicit rather than ignoring it as a bulk log.
            if target.suffix == ".log":
                target = target.with_suffix(".txt")
            shutil.copy2(root / name, target)
            if name == "singer/summary.json" and (root / "singer/sanitizer-reproduction/native.log").exists():
                record = json.loads(target.read_text())
                record["distributed_native_evidence"] = "singer/sanitizer-reproduction/native.txt"
                write_json(target, record)

    original = summarize_context(root)
    portable = summarize_context(bundle)
    checked = []
    for name, first, second in zip(
        ["performance", "average_precision", "context_effects", "pr_curves"],
        original[1:], portable[1:], strict=True,
    ):
        pd.testing.assert_frame_equal(first, second, check_exact=True)
        checked.append(name)
    if len(portable[0]) != expected_parents * 4:
        raise ValueError("Expected parents x two contexts x two methods")
    record = {"status": "passed", "independent_test_parents": len(pairs),
              "processed_context_runs": 2 * len(pairs), "method_context_rows": len(portable[0]),
              "exactly_matching_tables": checked,
              "raw_inference_inputs_distributed": False,
              "note": "Bundle fingerprints differ from source inference runs; resume is forbidden"}
    for target in [bundle / "bundle_verification.json", destination / "bundle_verification.json"]:
        write_json(target, record)
    (bundle / "README.md").write_text(
        "# Read-only processed results\n\n"
        f"{expected_parents} independent test parents, each with short and long input contexts. "
        "Only the same central 100 kb is scored. These are processed display bundles, "
        "not resumable inference runs. Predictions, truth-intersection segments, masks, "
        "software provenance and frozen operating points are included. "
        "Raw genotypes, ARGs, models and binaries are omitted.\n\n"
        "Run `ghostbench view --output reports/context-v4/explorer-results`.\n"
    )
    return record


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path("results/context-v4"))
    parser.add_argument("--destination", type=Path, default=Path("reports/context-v4"))
    parser.add_argument("--model", type=Path, default=Path("work/archie-anopheles/model.rds"))
    parser.add_argument("--expected-parents", type=int, default=40)
    parser.add_argument("--budget-seconds", type=int, default=21600)
    args = parser.parse_args()
    with Budget(args.root, args.budget_seconds):
        print(json.dumps(package(args.root, args.destination, args.model, args.expected_parents), indent=2))
    # Export the reconciled ledger, never a transient running=true snapshot.
    for target in [args.destination / "evidence/budget.json",
                   args.destination / "explorer-results/budget.json"]:
        shutil.copy2(args.root / "budget.json", target)

"""Budget-preserving entry point for the simulation-only laptop campaign."""

import json
import sys
from pathlib import Path

from .biology import model_signature
from .io import run_command, write_json
from .study import Budget, run_study


def initialize(config, root):
    root = Path(root).resolve()
    root.mkdir(parents=True, exist_ok=True)
    if not (root / "budget.json").exists():
        history = Path(config.get("budget_carryover", "results/research-v2/budget.json"))
        previous = json.loads(history.read_text()) if history.exists() else {"elapsed_seconds": 0}
        if previous.get("running"):
            raise ValueError("Reconcile the prior campaign before carrying its budget forward")
        write_json(root / "budget.json", {"running": False, "elapsed_seconds": previous["elapsed_seconds"],
            "limit_seconds": config.get("budget_seconds", 43200), "carried_from": str(history)})
        write_json(root / "budget_carryover.json", {"source": str(history), "record": previous})
    return root


def campaign(config, root, model, stage="core"):
    root = initialize(config, root)
    model = Path(model).resolve()
    if model.exists():
        metadata = json.loads((model.parent / "training_summary.json").read_text())
        if metadata.get("biology_signature") != model_signature(config):
            raise ValueError("Existing campaign model is incompatible; choose a new model directory")
    else:
        with Budget(root, config.get("budget_seconds", 43200)) as budget:
            spec = root / "training_config.json"
            write_json(spec, config)
            run_command([sys.executable, "-m", "ghostbench.campaign", str(spec), str(model.parent)],
                        root / "training.stdout.log", timeout=budget.remaining())
    if stage == "inferred":
        return inferred_subset(config, root, str(model))
    if stage != "train":
        return run_study(config, root, str(model), stage)


def inferred_subset(config, root, model):
    """A bounded threshold-transfer experiment on preassigned paired sequences."""
    import time

    from .convergence import pilot
    from .registry import digest, validate_complete
    from .study import batch, experiment_config

    frozen = json.loads((root / "frozen_thresholds.json").read_text())
    for record in frozen["validation_runs"]:
        _, manifest = validate_complete(record["path"])
        if manifest["fingerprint"] != record["fingerprint"]:
            raise ValueError("Frozen validation provenance changed")
    old = root / "inferred_budget.json"
    spent = json.loads(old.read_text())["elapsed_seconds"] if old.exists() else 0
    with Budget(root, config.get("budget_seconds", 43200)) as budget:
        started = time.monotonic()
        allowance = min(7200-spent, budget.remaining())
        if allowance <= 0:
            return
        limit = budget.deadline
        budget.deadline = min(limit, started+allowance)
        settings = config | {"arg_source": "inferred", "inference_polarization": 0.99,
                             "pilot_budget_seconds": min(allowance, 5400)}
        try:
            report = pilot(settings, root / "pilot")
            if report["status"] != "screened":
                return
            settings.update(report["selected_settings"])
            settings.update(convergence_status="screened", calibration_status="threshold-transfer",
                            pilot_fingerprint=digest(root / "pilot/pilot.json"))
            thresholds = {"archie": frozen["thresholds"]["archie"], "trace": frozen["thresholds"]["trace_true_arg"]}
            jobs = []
            for replicate in range(3):
                for index, scenario in enumerate(config["scenarios"]):
                    if scenario["name"] not in {"null", "recent", "older"}:
                        continue
                    original = root / "test" / scenario["name"] / str(replicate)
                    _, manifest = validate_complete(original)
                    parameters = experiment_config(settings, "test", manifest["identity"]["config"]["seed"],
                        scenario["name"], replicate, {key: value for key, value in scenario.items() if key != "name"})
                    jobs.append({"config": parameters, "output": str(root / "inferred" / scenario["name"] / str(replicate)),
                                 "model": str(model), "thresholds": thresholds})
            batch(jobs, settings, root, budget)
            # msprime is deterministic: verify identical inference sequences and masks.
            for job in jobs:
                if not (Path(job["output"]) / "manifest.json").exists():
                    continue
                data, manifest = validate_complete(job["output"])
                original, _ = validate_complete(root / "test" / job["config"]["scenario"] / str(job["config"]["replicate"]))
                for name in ["inputs/sequences.vcf", "inputs/callable.tsv", "inputs/samples.tsv"]:
                    if digest(data / name) != digest(original / name):
                        raise ValueError("Inferred subset does not match the primary input sequence")
        finally:
            write_json(old, {"elapsed_seconds": spent+time.monotonic()-started, "limit_seconds": 7200})


if __name__ == "__main__":
    from .archie import train
    train(json.loads(Path(sys.argv[1]).read_text()), sys.argv[2])

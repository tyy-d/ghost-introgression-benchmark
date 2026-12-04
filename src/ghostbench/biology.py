"""Published mosquito demography and explicit, hypothetical donor extensions."""

import hashlib
import json

import msprime

MODEL = "GabonAg1000G_1A17"
BIOLOGY_KEYS = ["demographic_model", "mutation_model", "effective_size", "donor_split",
                "reference_split", "mutation_rate", "recombination_rate", "window_size",
                "target_diploids", "reference_diploids", "training_scenarios"]


def backbone():
    import stdpopsim

    if stdpopsim.__version__ != "0.3.0":
        raise ValueError("This study requires the pinned stdpopsim 0.3.0 catalog")
    model = stdpopsim.get_species("AnoGam").get_demographic_model(MODEL)
    epochs = [{"time_generations": 0.0, "effective_size": float(model.model.populations[0].initial_size)}]
    epochs += [{"time_generations": float(event.time), "effective_size": float(event.initial_size)}
               for event in model.model.events]
    payload = {"species": "AnoGam", "model": MODEL, "stdpopsim": stdpopsim.__version__,
               "epochs": epochs, "mutation_rate": float(model.mutation_rate),
               "source": "https://doi.org/10.1038/nature24995",
               "rate_source": "https://github.com/popsim-consortium/stdpopsim/blob/0.3.0/stdpopsim/catalog/AnoGam/species.py"}
    payload["sha256"] = hashlib.sha256(json.dumps(payload, sort_keys=True).encode()).hexdigest()
    return payload


def model_signature(config):
    payload = {key: config.get(key) for key in BIOLOGY_KEYS}
    payload["allele_policy"] = "ancestral=0;single-alt=1;exclude historical third alleles"
    if config.get("demographic_model") == MODEL:
        payload["backbone_sha256"] = backbone()["sha256"]
    return hashlib.sha256(json.dumps(payload, sort_keys=True).encode()).hexdigest()


def demography(config, fraction=None):
    size_multiplier = float(config.get("simulation_size_multiplier", 1.0))
    if not 0 < size_multiplier < float("inf"):
        raise ValueError("Simulation population-size multiplier must be finite and positive")
    donor_time, ref_time = config["donor_split"], config["reference_split"]
    if not 0 < config["admixture_time"] < ref_time < donor_time:
        raise ValueError("Require pulse < target/reference split < donor split, in generations")
    published = backbone() if config.get("demographic_model") == MODEL else None
    if config.get("demographic_model") and published is None:
        raise ValueError("Unknown demographic model")
    if published and config["mutation_rate"] != published["mutation_rate"]:
        raise ValueError("Preserve the mutation rate used to infer the published history")
    ancient_size = published["epochs"][-1]["effective_size"] if published else config.get("simulation_effective_size", config["effective_size"])
    demo = msprime.Demography()
    for name in ["target", "reference", "donor", "modern", "ancestor"]:
        size = published["epochs"][0]["effective_size"] if published and name in {"target", "reference"} else ancient_size
        demo.add_population(name=name, initial_size=size * size_multiplier)
    if published:
        for name in ["target", "reference"]:
            for epoch in published["epochs"][1:]:
                if epoch["time_generations"] < ref_time:
                    demo.add_population_parameters_change(time=epoch["time_generations"],
                        initial_size=epoch["effective_size"] * size_multiplier, population=name)
    proportion = config["admixture_fraction"] if fraction is None else fraction
    if not 0 <= proportion <= 1:
        raise ValueError("Admixture fraction must be a probability")
    if proportion:
        demo.add_mass_migration(time=config["admixture_time"], source="target", dest="donor", proportion=proportion)
    if config.get("reference_admixture_fraction", 0):
        demo.add_mass_migration(time=config["admixture_time"], source="reference", dest="donor", proportion=config["reference_admixture_fraction"])
    if config.get("ancestral_structure"):
        for source, dest in [("modern", "donor"), ("donor", "modern")]:
            demo.add_migration_rate_change(time=ref_time+1, source=source, dest=dest, rate=1e-6)
    demo.add_population_split(time=ref_time, derived=["target", "reference"], ancestral="modern")
    demo.add_population_split(time=donor_time, derived=["modern", "donor"], ancestral="ancestor")
    demo.sort_events()
    demo.validate()
    return demo


def methods(config):
    source = config.get("arg_source", "both")
    if source not in {"true", "inferred", "both"}:
        raise ValueError("arg_source must be true, inferred, or both")
    return ["archie"] + (["trace"] if source in {"inferred", "both"} else []) + (["trace_true_arg"] if source in {"true", "both"} else [])


def panel(config):
    return "oracle-genealogy" if config.get("arg_source") == "true" else "inferred-genealogy"

"""Exercise the delivered full-data explorer and preserve acceptance evidence."""

import argparse
import json
import os
import shutil
import sys
from pathlib import Path

from ghostbench.context_launch import validate_frozen_execution
from ghostbench.io import run_command, write_json
from ghostbench.registry import digest
from ghostbench.study import Budget


def check_explorer(bundle):
    from streamlit.testing.v1 import AppTest

    os.environ["GHOSTBENCH_RESULTS"] = str(bundle.resolve())
    frozen = bundle / "frozen_thresholds.json"
    before = digest(frozen)
    app = AppTest.from_file(str(Path("src/ghostbench/explorer.py").resolve()), default_timeout=180).run()
    assert not app.exception, app.exception
    assert [tab.label for tab in app.tabs] == ["Performance", "Ancestry tracks", "Run quality"]
    context = next(box for box in app.selectbox if box.label == "Input context")
    assert set(context.options) == {"long", "short"}
    context.set_value("short").run()
    assert not app.exception, app.exception
    preview = next(box for box in app.checkbox if box.label.startswith("Preview"))
    preview.set_value(True).run()
    assert not app.exception, app.exception
    assert any("EXPLORATORY PREVIEW" in warning.value for warning in app.warning)
    assert digest(frozen) == before
    return {"tabs": 3, "both_contexts_opened": True, "preview_visibly_labeled": True,
            "frozen_threshold_file_unchanged": True, "exceptions": 0}


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root',type=Path,default=Path('results/context-v4'))
    parser.add_argument('--destination',type=Path,default=Path('reports/context-v4'))
    parser.add_argument('--budget-seconds',type=int,default=21600)
    parser.add_argument('--explorer-only',action='store_true')
    args=parser.parse_args()
    root,destination=args.root,args.destination
    os.environ.update(MPLCONFIGDIR=str(Path(".cache/matplotlib").resolve()),
                      PYTEST_DISABLE_PLUGIN_AUTOLOAD="1", OMP_NUM_THREADS="1",
                      OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
    if args.explorer_only:
        write_json(destination / "explorer_verification.json",
                   check_explorer(destination / "explorer-results"))
    else:
        with Budget(root, args.budget_seconds) as budget:
            run_command([sys.executable, "-m", "pytest", "-p", "no:debugging", "-p", "no:capture",
                         "-q", "--junitxml", str(destination / "tests.xml")],
                        root / "final-tests.log", timeout=min(300, budget.remaining()))
            run_command([sys.executable, __file__, "--explorer-only", "--destination", str(destination)],
                        root / "explorer-verification.log", timeout=min(600, budget.remaining()))
            validate_frozen_execution(root, Path("work/archie-anopheles/model.rds"))
            write_json(destination / "verification.json", {
                "status": "passed", "frozen_source_and_model_unchanged": True,
                "independent_reproduction": json.loads((root / "reproduction.json").read_text())["status"],
                "portable_aggregation": json.loads((destination / "bundle_verification.json").read_text())["status"],
                "explorer": json.loads((destination / "explorer_verification.json").read_text()),
            })
        for target in [destination / "evidence/budget.json", destination / "explorer-results/budget.json"]:
            shutil.copy2(root / "budget.json", target)
        print((destination / "verification.json").read_text())

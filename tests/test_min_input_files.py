"""The workflow needs at least two mzML files (issue 27).

FeatureLinkerUnlabeledKD stops with "At least two maps must be given!" on a
single feature map. The workflow used to start with one file anyway and fail
after feature detection. It now says so before it runs any tool.
"""
import sys
from collections import defaultdict
from pathlib import Path
from unittest.mock import MagicMock

import pandas as pd
import pytest

pytest.importorskip("streamlit")
pytest.importorskip("pyopenms")

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))


@pytest.fixture(scope="module")
def workflow_class():
    """Workflow, imported for this module only.

    Other tests import src.workflow.* with a mocked streamlit and need those
    modules to be imported fresh, so the ones imported here are dropped again.
    """
    before = set(sys.modules)
    from src.UmetaFlowTOPPWorkflow import Workflow

    yield Workflow
    for name in set(sys.modules) - before:
        if name == "src" or name.startswith("src."):
            del sys.modules[name]


def _workflow(workflow_class, tmp_path, files):
    """A Workflow whose mzML-files.tsv selects `files`, with a recording executor."""
    workflow_dir = tmp_path / "workflow" / "umetaflow"
    workflow_dir.mkdir(parents=True)
    pd.DataFrame(
        {"file name": files, "use in workflows": [True] * len(files)}
    ).to_csv(tmp_path / "workflow" / "mzML-files.tsv", sep="\t", index=False)

    wf = object.__new__(workflow_class)
    wf.workflow_dir = workflow_dir
    wf.params = defaultdict(bool, expert_mode=True)
    wf.logger = MagicMock()
    wf.executor = MagicMock()
    wf.file_manager = MagicMock()
    return wf


def _logged(wf):
    return " ".join(str(call.args[0]) for call in wf.logger.log.call_args_list)


@pytest.mark.parametrize("files", [[], ["a.mzML"]])
def test_fewer_than_two_files_stop_before_any_tool(workflow_class, tmp_path, files):
    wf = _workflow(workflow_class, tmp_path, files)

    assert wf._run_steps() is False

    assert "Select at least two mzML files" in _logged(wf)
    wf.executor.run_topp.assert_not_called()
    wf.executor.run_python.assert_not_called()


def test_two_files_start_the_run(workflow_class, tmp_path):
    wf = _workflow(workflow_class, tmp_path, ["a.mzML", "b.mzML"])
    wf.executor.run_topp.side_effect = RuntimeError("first tool reached")

    with pytest.raises(RuntimeError, match="first tool reached"):
        wf._run_steps()

    assert wf.executor.run_topp.call_args.args[0] == "FeatureFinderMetabo"
    assert "Number of input mzML files: 2" in _logged(wf)

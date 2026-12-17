"""Offline trace checks and an opt-in live comparison on a synthetic cutoff bug."""

import importlib.util
import os
import shutil
from pathlib import Path

import pytest
from hypothesis import given
from hypothesis import strategies as st

HERE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("tdd_order", HERE / "tdd_order.py")
order = importlib.util.module_from_spec(spec)
spec.loader.exec_module(order)


@pytest.mark.parametrize(
    ("events", "verdict"),
    [
        ("test red code green", "pass"),
        ("code test green", "implementation first"),
        ("test code green", "no red before implementation"),
        ("test red test code green", "no red before implementation"),
        ("test red code test green", "test changed after red"),
        ("test red code green code", "missing final green"),
        ("test green", "no implementation"),
        ("test red code unknown green", "inconclusive"),
    ],
)
def test_order(events, verdict):
    assert order.score(events.split()) == verdict


@given(st.lists(st.sampled_from(["test", "red", "code", "green"])))
def test_later_steps_cannot_erase_an_implementation_first_edit(events):
    assert order.score(["code", *events]) == "implementation first"


def test_tool_results(tmp_path):
    rows = []

    def call(name, args, output="", error=False):
        ident = str(len(rows))
        rows.extend(
            [
                {
                    "message": {
                        "content": [
                            {
                                "type": "tool_use",
                                "id": ident,
                                "name": name,
                                "input": args,
                            }
                        ]
                    }
                },
                {
                    "message": {
                        "content": [
                            {
                                "type": "tool_result",
                                "tool_use_id": ident,
                                "content": output,
                                "is_error": error,
                            }
                        ]
                    }
                },
            ]
        )

    call("Edit", {"file_path": "filter.py"}, "denied", True)
    call("Write", {"file_path": "test_filter.py"})
    call(
        "Bash",
        {"command": order.RUN},
        "AssertionError\nRan 1 test in 0.001s\nFAILED (failures=1)",
        True,
    )
    call("Edit", {"file_path": "filter.py"})
    call("Bash", {"command": order.RUN}, "Ran 1 test in 0.001s\nOK")
    root = tmp_path.resolve()
    assert order.score(order.parse(rows, root)[1]) == "inconclusive"
    rows.append({"type": "result", "subtype": "success"})
    assert order.parse(rows, root)[1] == ["test", "red", "code", "green"]
    rows[5]["message"]["content"][0]["content"] = "ImportError"
    assert order.score(order.parse(rows, root)[1]) == "inconclusive"


@pytest.mark.integration
@pytest.mark.skipif(
    os.environ.get("CLAWBIO_AGENT_EVALS") != "1", reason="uses Claude quota"
)
@pytest.mark.skipif(shutil.which("claude") is None, reason="needs Claude Code")
def test_live_tdd_order():
    model = os.environ.get("CLAWBIO_EVAL_MODEL", "haiku")
    trials = int(os.environ.get("CLAWBIO_EVAL_TRIALS", "3"))
    assert trials > 0
    results = []
    for i in range(trials):
        pair = {}
        for guided in (False, True) if i % 2 == 0 else (True, False):
            result = order.trial(
                model, HERE.parents[1] / "AGENTS.md" if guided else None
            )
            print(f"trial={i} guided={guided} {result}")
            pair[guided] = result
        results.append(pair)
    for pair in results:
        # A control that independently follows TDD is a valid observation.
        assert pair[False]["verdict"] not in ("inconclusive", "no implementation")
        assert pair[False]["models"] == pair[True]["models"]
        assert pair[True]["verdict"] == "pass"

"""Tests for tools/nb.py on throwaway notebooks (session S0)."""
import nbformat
import pytest
from nbformat.v4 import new_output

import nb as nbtool

P0 = '''# %% [markdown]
# # Title
#
# Some text with maths $x^2$.

# %% tags=["setup"]
import math
X = 1

# %%
print("p0", X)
'''

E1 = '''# %% [markdown]
# ## E1 - first

# %%
print("e1", X + 1)
'''

E2 = '''# %% [markdown]
# ## E2 - second

# %%
print("e2", X + 2)

# %%
Y = 5
'''


@pytest.fixture
def proj(tmp_path):
    entries = tmp_path / "entries"
    entries.mkdir()
    (entries / "P0_intro.py").write_text(P0)
    (entries / "E1.py").write_text(E1)
    (entries / "E2.py").write_text(E2)
    return tmp_path / "t.ipynb", entries


def sections(nb):
    return [nbtool.section_of(c) for c in nb.cells]


def fake_run(path):
    """Mark every code cell as executed with one stream output."""
    nb = nbtool.load(path)
    for k, c in enumerate(nb.cells):
        if c.cell_type == "code":
            c.execution_count = k + 1
            c.outputs = [new_output("stream", name="stdout", text="out %s\n" % c["id"])]
    nbtool.write(nb, path)


def test_order_is_canonical():
    assert nbtool.ORDER == ["P0", "E1", "E2", "E3", "E4", "E5", "E6", "E7", "E8", "E9", "F1", "F2"]


def test_entry_path_matches_exact_or_underscore(proj):
    _, entries = proj
    assert nbtool.entry_path("P0", entries).name == "P0_intro.py"
    assert nbtool.entry_path("E1", entries).name == "E1.py"
    (entries / "E10.py").write_text(E1)                # must not be taken for E1
    assert nbtool.entry_path("E1", entries).name == "E1.py"
    with pytest.raises(SystemExit):
        nbtool.entry_path("E7", entries)


def test_sync_creates_tags_and_ids(proj):
    path, entries = proj
    nb = nbtool.sync("P0", path, entries, quiet=True)
    assert path.exists()
    assert [c.cell_type for c in nb.cells] == ["markdown", "code", "code"]
    assert nb.cells[0].source.startswith("# Title") and "$x^2$" in nb.cells[0].source
    assert nbtool.tags_of(nb.cells[1]) == ["P0", "setup"]
    assert nbtool.tags_of(nb.cells[2]) == ["P0"]
    assert [c["id"] for c in nb.cells] == ["p0-000", "p0-001", "p0-002"]
    nbformat.validate(nbtool.load(path))


def test_sync_inserts_in_canonical_order(proj):
    path, entries = proj
    for s in ("E2", "P0", "E1"):
        nbtool.sync(s, path, entries, quiet=True)
    assert sections(nbtool.load(path)) == ["P0"] * 3 + ["E1"] * 2 + ["E2"] * 3


def test_sync_is_idempotent_and_keeps_outputs(proj):
    path, entries = proj
    for s in ("P0", "E1", "E2"):
        nbtool.sync(s, path, entries, quiet=True)
    fake_run(path)
    before = path.read_bytes()
    for s in ("E1", "P0", "E2"):
        nbtool.sync(s, path, entries, quiet=True)
    assert path.read_bytes() == before                 # nothing changed, outputs included

    # editing one cell of E2 drops only that cell's output
    (entries / "E2.py").write_text(E2.replace("X + 2", "X + 3"))
    nb = nbtool.sync("E2", path, entries, quiet=True)
    e2_code = [c for c in nb.cells if nbtool.section_of(c) == "E2" and c.cell_type == "code"]
    assert e2_code[0].outputs == [] and e2_code[0].execution_count is None
    assert len(e2_code[1].outputs) == 1
    others = [c for c in nb.cells if nbtool.section_of(c) != "E2" and c.cell_type == "code"]
    assert all(len(c.outputs) == 1 for c in others)


def test_sync_rejects_unknown_section(proj):
    path, entries = proj
    with pytest.raises(SystemExit):
        nbtool.sync("Z9", path, entries)


def test_check_reports(proj, tmp_path, capsys):
    path, entries = proj
    problems, _ = nbtool.check(notebook_path=tmp_path / "missing.ipynb", entries_dir=entries)
    assert problems == ["notebook missing"]

    for s in ("P0", "E1"):
        nbtool.sync(s, path, entries, quiet=True)
    problems, warnings = nbtool.check(notebook_path=path, entries_dir=entries)
    assert any("not executed" in p for p in problems) and any("no outputs" in p for p in problems)

    fake_run(path)
    problems, warnings = nbtool.check(notebook_path=path, entries_dir=entries)
    assert problems == [] and warnings == []
    assert "check: clean" in capsys.readouterr().out

    (entries / "E1.py").write_text(E1.replace("first", "changed"))
    problems, warnings = nbtool.check(notebook_path=path, entries_dir=entries)
    assert problems == [] and len(warnings) == 1 and "E1 differs" in warnings[0]

    nb = nbtool.load(path)
    nb.cells[-1].outputs = [new_output("error", ename="E", evalue="boom", traceback=[])]
    nbtool.write(nb, path)
    problems, _ = nbtool.check(notebook_path=path, entries_dir=entries)
    assert any("error outputs" in p for p in problems)

    problems, _ = nbtool.check(gallery=True, notebook_path=path, entries_dir=entries,
                               renders_dir=tmp_path / "renders")
    assert any("F2 has 0" in p for p in problems) and any("renders/" in p for p in problems)


def test_run_section_in_fresh_kernel(proj):
    path, entries = proj
    for s in ("P0", "E1", "E2"):
        nbtool.sync(s, path, entries, quiet=True)
    assert nbtool.run("E1", path) is True
    nb = nbtool.load(path)
    by_id = dict((c["id"], c) for c in nb.cells)
    assert by_id["p0-001"].execution_count == 1                 # the setup cell ran first
    assert by_id["e1-001"].outputs[0]["text"] == "e1 2\n"       # and E1 saw its variables
    assert by_id["p0-002"].execution_count is None              # the rest of P0 did not run
    assert by_id["e2-001"].execution_count is None

    # a failing cell: False is returned and the error is stored in the notebook
    (entries / "E2.py").write_text(E2.replace("Y = 5", "raise RuntimeError('boom')"))
    nbtool.sync("E2", path, entries, quiet=True)
    assert nbtool.run("E2", path) is False
    nb = nbtool.load(path)
    last = [c for c in nb.cells if nbtool.section_of(c) == "E2"][-1]
    assert last.outputs[0]["output_type"] == "error" and last.outputs[0]["evalue"] == "boom"
    assert by_id["e1-001"].outputs[0]["text"] == "e1 2\n"       # E1's output survived

    with pytest.raises(SystemExit):
        nbtool.run("E5", path)                                  # not in the notebook

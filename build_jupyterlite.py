"""Convert the calculator QMD into a JupyterLite site under docs/lite."""

from __future__ import annotations

import json
import shutil
import subprocess
import tempfile
from pathlib import Path


ROOT = Path(__file__).resolve().parent
QMD_FILE = ROOT / "LNA_LNA_duplex_calc.qmd"
MODEL_FILE = ROOT / "lna_duplex_calculator.py"
OUTPUT_DIR = ROOT / "docs" / "lite"


def clean_notebook_frontmatter(notebook_file: Path) -> None:
    """Keep QMD settings out of notebook text and present a readable first cell."""
    notebook = json.loads(notebook_file.read_text(encoding="utf-8"))
    for cell in notebook["cells"]:
        if cell["cell_type"] != "markdown":
            continue

        source = "".join(cell["source"])
        lines = source.splitlines(keepends=True)
        if not lines or lines[0].strip() != "---":
            continue

        closing_line = next(
            (
                index
                for index, line in enumerate(lines[1:], start=1)
                if line.strip() == "---"
            ),
            None,
        )
        if closing_line is None:
            raise RuntimeError("The QMD frontmatter does not have a closing delimiter.")

        body = "".join(lines[closing_line + 1:]).lstrip()
        cell["source"] = (
            "# LNA Duplex and Mismatch Calculator\n\n" + body
        ).splitlines(keepends=True)
        notebook.setdefault("metadata", {})["title"] = (
            "LNA Duplex and Mismatch Calculator"
        )
        notebook_file.write_text(
            json.dumps(notebook, ensure_ascii=False, indent=1) + "\n",
            encoding="utf-8",
        )
        return

    raise RuntimeError("Could not find the QMD frontmatter cell in the notebook.")


def bundle_model_into_notebook(notebook_file: Path) -> None:
    """Embed the Python module in the notebook so browser kernels need no file import."""
    notebook = json.loads(notebook_file.read_text(encoding="utf-8"))
    for cell in notebook["cells"]:
        if cell["cell_type"] != "code":
            continue
        if "from lna_duplex_calculator import" not in "".join(cell["source"]):
            continue

        # JupyterLite's browser filesystem is not the local Python import path.
        cell["source"] = MODEL_FILE.read_text(encoding="utf-8").splitlines(
            keepends=True
        )
        notebook_file.write_text(
            json.dumps(notebook, ensure_ascii=False, indent=1) + "\n",
            encoding="utf-8",
        )
        return

    raise RuntimeError("Could not find the model-import cell in the converted notebook.")


def main() -> None:
    """Build the notebook and static browser-Python site without touching docs peers."""
    with tempfile.TemporaryDirectory(prefix="lna-jupyterlite-") as temporary:
        temporary_path = Path(temporary)
        notebook_file = temporary_path / "LNA_LNA_duplex_calc.ipynb"
        content_dir = temporary_path / "content"
        content_dir.mkdir()

        # Quarto preserves the QMD's Markdown and Python chunks as notebook cells.
        subprocess.run(
            [
                "quarto",
                "convert",
                str(QMD_FILE),
                "--output",
                str(notebook_file),
            ],
            check=True,
            cwd=ROOT,
        )
        clean_notebook_frontmatter(notebook_file)
        bundle_model_into_notebook(notebook_file)
        shutil.copy2(notebook_file, content_dir / notebook_file.name)
        shutil.copy2(MODEL_FILE, content_dir / MODEL_FILE.name)

        # The JupyterLite builder only writes to docs/lite; other Pages files stay intact.
        subprocess.run(
            [
                "jupyter",
                "lite",
                "build",
                "--lite-dir",
                str(temporary_path),
                "--contents",
                "content",
                "--output-dir",
                str(OUTPUT_DIR),
                "--no-sourcemaps",
            ],
            check=True,
            cwd=ROOT,
        )


if __name__ == "__main__":
    main()

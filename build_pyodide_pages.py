"""Render the two Pyodide-backed QMD pages without cleaning docs/."""

from __future__ import annotations

import shutil
import subprocess
import tempfile
from pathlib import Path


# Resolve every input and output relative to this script, not the caller's cwd.
ROOT = Path(__file__).resolve().parent
DOCS = ROOT / "docs"
MODEL = ROOT / "lna_duplex_calculator.py"
# Render the standalone mismatch preview and the combined LNA calculator.
QMD_PAGES = (
    ROOT / "deltatmfinder_pyodide.qmd",
    ROOT / "LNA_LNA_duplex_calc.qmd",
)


# Render to a temporary directory so unrelated published docs are never removed.
def main() -> None:
    """Render each QMD to temporary output, then copy only its page assets."""
    with tempfile.TemporaryDirectory(prefix="lna-pyodide-pages-") as temporary:
        output = Path(temporary)
        for source in QMD_PAGES:
            # Quarto produces each page and its runtime assets away from docs/.
            subprocess.run(
                [
                    "quarto",
                    "render",
                    str(source),
                    "--output-dir",
                    str(output),
                ],
                check=True,
                cwd=ROOT,
            )

            # Fail loudly if rendering did not create the expected page.
            html_file = output / f"{source.stem}.html"
            if not html_file.is_file():
                raise FileNotFoundError(f"Quarto did not create {html_file}")
            html = html_file.read_text(encoding="utf-8")
            html_file.write_text(
                "\n".join(line.rstrip() for line in html.splitlines()) + "\n",
                encoding="utf-8",
            )
            shutil.copy2(html_file, DOCS / html_file.name)

            # Copy the generated page and any sibling theme/runtime assets.
            asset_dir = output / f"{source.stem}_files"
            if asset_dir.is_dir():
                shutil.copytree(
                    asset_dir,
                    DOCS / asset_dir.name,
                    dirs_exist_ok=True,
                )

        # Both rendered pages load the same browser-side Python source.
        shutil.copy2(MODEL, DOCS / MODEL.name)


# Run the build only when invoked directly, not when imported by tooling.
if __name__ == "__main__":
    main()

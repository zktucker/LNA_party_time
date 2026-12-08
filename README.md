# LNA_thermodynamics_calculators
Custom applet that can calculate the melting temperatures of duplexes of PCR reagents. Handles special cases using LNA's that most apps cannot calculate.

The QMD source for the browser-based Python calculator is `LNA_LNA_duplex_calc.qmd`. Its model calculations live in `lna_duplex_calculator.py`.

## Build the JupyterLite calculator

The duplex calculator uses JupyterLite so its Python `ipywidgets` callbacks can run entirely in the browser on GitHub Pages. Install the pinned site-builder packages, make sure Quarto is installed, and run:

```powershell
py -3.13 -m pip install -r jupyterlite-requirements.txt
py -3.13 build_jupyterlite.py
```

The build converts the QMD into a notebook and writes the static site to `docs/lite/`, without overwriting the other pages in `docs/`. Deploy the resulting `docs/` folder to GitHub Pages. The stable entry page is [docs/LNA_LNA_duplex_calc.html](docs/LNA_LNA_duplex_calc.html); users need to choose **Run > Run All Cells** once the notebook opens.

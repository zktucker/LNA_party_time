# LNA_thermodynamics_calculators
Custom applet that can calculate the melting temperatures of duplexes of PCR reagents. Handles special cases using LNA's that most apps cannot calculate.

The calculators' thermodynamic calculations live in `lna_duplex_calculator.py` and run in the browser through Pyodide. The source pages are `LNA_LNA_duplex_calc.qmd` and `deltatmfinder_pyodide.qmd`; the latter is a parallel preview that leaves the current deltaTmFinder available.

## Render the Pyodide calculators

Install Quarto, then run the page builder:

```powershell
py -3.13 build_pyodide_pages.py
```

The builder renders both QMDs into a temporary directory, copies only their HTML and required assets into `docs/`, and places the shared Python model beside them. This preserves the existing static deltaTmFinder. Published calculators download Pyodide from jsDelivr on first use; visitors do not need a local Python installation, notebook, or server.

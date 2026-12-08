// This bridge loads the Python model, passes form values into Pyodide, and
// displays the returned JSON. All thermodynamic calculations stay in Python.
(() => {
  const PYODIDE_VERSION = "0.27.7";
  const MODEL_URL = "./lna_duplex_calculator.py";
  const calculator = document.getElementById("calculator-form");
  const calculateButton = document.getElementById("calculate");
  const status = document.getElementById("status");
  const results = document.getElementById("results");
  let pythonPromise;

  function loadPython() {
    if (!pythonPromise) {
      pythonPromise = (async () => {
        const script = document.createElement("script");
        script.src = `https://cdn.jsdelivr.net/pyodide/v${PYODIDE_VERSION}/full/pyodide.js`;
        const scriptLoaded = new Promise((resolve, reject) => {
          script.addEventListener("load", resolve, { once: true });
          script.addEventListener(
            "error",
            () => reject(new Error("Could not load the Pyodide runtime.")),
            { once: true }
          );
        });
        document.head.appendChild(script);
        await scriptLoaded;

        const runtime = await window.loadPyodide({
          indexURL: `https://cdn.jsdelivr.net/pyodide/v${PYODIDE_VERSION}/full/`
        });
        const sourceResponse = await fetch(MODEL_URL);
        if (!sourceResponse.ok) {
          throw new Error(`Could not load the Python model (${sourceResponse.status}).`);
        }
        await runtime.runPythonAsync(await sourceResponse.text());
        return runtime;
      })().catch((error) => {
        pythonPromise = null;
        throw error;
      });
    }
    return pythonPromise;
  }

  function readValue(id) {
    const input = document.getElementById(id);
    return input ? input.value : "";
  }

  function buildRequest() {
    return {
      model: calculator.dataset.model,
      sequence: readValue("sequence"),
      perfect_complement: readValue("perfect"),
      mismatch_complement: readValue("mismatch"),
      concentration_nm: readValue("concentration"),
      sodium_mm: readValue("sodium"),
      magnesium_mm: readValue("magnesium"),
      dntp_mm: readValue("dntp"),
      sbt_concentration_um: readValue("sbt-concentration"),
      duplex_type: readValue("duplex-type")
    };
  }

  function addResultCard(title, entries) {
    const card = document.createElement("section");
    card.className = "result-card";
    const heading = document.createElement("h2");
    heading.textContent = title;
    card.appendChild(heading);

    const table = document.createElement("table");
    for (const [label, value] of entries) {
      const row = document.createElement("tr");
      const headingCell = document.createElement("th");
      const valueCell = document.createElement("td");
      headingCell.textContent = label;
      valueCell.textContent = String(value);
      row.append(headingCell, valueCell);
      table.appendChild(row);
    }
    card.appendChild(table);
    results.appendChild(card);
  }

  function displayMismatch(result) {
    addResultCard("Mismatch discrimination (modified Santa Lucia model)", [
      ["Oligonucleotide", result.sequence],
      ["Perfect complement", result.perfect_complement],
      ["Mismatch complement", result.mismatch_complement],
      ["Perfect-match Tm", `${result.tm_perfect_c.toFixed(2)} °C`],
      ["Mismatch Tm", `${result.tm_mismatch_c.toFixed(2)} °C`],
      ["ΔTm (perfect - mismatch)", `${result.delta_tm_c.toFixed(2)} °C`],
      [
        "Perfect-match ΔH / ΔS",
        `${result.dh_perfect.toFixed(2)} kcal/mol / ${result.ds_perfect.toFixed(2)} cal/(mol·K)`
      ],
      [
        "Mismatch ΔH / ΔS",
        `${result.dh_mismatch.toFixed(2)} kcal/mol / ${result.ds_mismatch.toFixed(2)} cal/(mol·K)`
      ]
    ]);

    for (const warning of result.warnings) {
      const message = document.createElement("p");
      message.className = "warning";
      message.textContent = `Warning: ${warning}`;
      results.appendChild(message);
    }
    if (result.fallback_stacks.length) {
      const message = document.createElement("p");
      message.className = "warning";
      message.textContent =
        "Legacy neutral (ΔH, ΔS) fallback used for unlisted stacks: " +
        result.fallback_stacks.join(", ");
      results.appendChild(message);
    }
  }

  function displaySbt(result) {
    addResultCard("Perfect duplex (SBT model)", [
      ["Predicted Tm", `${result.tm_c.toFixed(2)} °C`],
      ["Complement", result.complement],
      ["Length", `${result.length} bases`],
      ["GC content", `${result.gc_percent.toFixed(1)}%`],
      ["LNA bases", result.lna_count],
      ["Free Mg2+", `${result.free_magnesium_mm.toFixed(3)} mM`],
      [
        "Extended LNA:LNA hyperstabilization",
        `${result.hyperstabilization_kcal.toFixed(3)} kcal/mol`
      ]
    ]);
  }

  function displayModelError(title, message) {
    const error = document.createElement("p");
    error.className = "error";
    error.textContent = `${title}: ${message}`;
    results.appendChild(error);
  }

  async function calculate() {
    calculateButton.disabled = true;
    status.textContent = "Loading Python calculator…";
    status.className = "status";
    results.replaceChildren();
    try {
      const runtime = await loadPython();
      runtime.globals.set("_browser_request", JSON.stringify(buildRequest()));
      try {
        const responseJson = await runtime.runPythonAsync(
          "calculate_browser_request(_browser_request)"
        );
        const response = JSON.parse(responseJson);
        if (response.error) throw new Error(response.error);
        if (response.sbt) displaySbt(response.sbt);
        if (response.mismatch) displayMismatch(response.mismatch);
        if (response.sbt_error) {
          displayModelError("Perfect-duplex calculation", response.sbt_error);
        }
        if (response.mismatch_error) {
          displayModelError("Mismatch comparison", response.mismatch_error);
        }
      } finally {
        runtime.globals.delete("_browser_request");
      }
      status.textContent =
        responseModelHasErrors() ? "Calculation completed with errors." : "Calculation complete.";
    } catch (error) {
      status.textContent = `Calculation error: ${error.message}`;
      status.className = "error";
    } finally {
      calculateButton.disabled = false;
    }
  }

  function responseModelHasErrors() {
    return results.querySelector(".error") !== null;
  }

  function updatePreset() {
    const presets = {
      standard: {
        "sbt-concentration": "0.25",
        concentration: "200",
        sodium: "50",
        magnesium: "0",
        dntp: "0"
      },
      qpcr: {
        "sbt-concentration": "0.20",
        concentration: "200",
        sodium: "50",
        magnesium: "3",
        dntp: "0.8"
      }
    };
    const values = presets[readValue("preset")];
    if (!values) return;
    for (const [id, value] of Object.entries(values)) {
      const input = document.getElementById(id);
      if (input) input.value = value;
    }
  }

  calculateButton.addEventListener("click", calculate);
  const preset = document.getElementById("preset");
  if (preset) preset.addEventListener("change", updatePreset);
  for (const input of calculator.querySelectorAll("input")) {
    input.addEventListener("keydown", (event) => {
      if (event.key === "Enter") calculate();
    });
  }
})();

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

  // Load Pyodide and the shared Python thermodynamics module only once per page.
  // If loading fails, clear the cached promise so a later click can retry.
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

  // Read a single form field; absent controls are empty on the mismatch-only page.
  function readValue(id) {
    const input = document.getElementById(id);
    return input ? input.value : "";
  }

  // Serialize the form values without doing any thermodynamic work in JavaScript.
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

  // Render Python's named results as a simple, accessible HTML table.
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

  // Show the Santa Lucia model's own perfect-vs-mismatch comparison.
  // In duplex mode, clarify that this is independent from the SBT result above.
  function displayMismatch(result) {
    if (calculator.dataset.model === "duplex") {
      const note = document.createElement("p");
      note.className = "model-note";
      note.textContent =
        "Separate calculation: this mismatch-complement Tm comes from the modified Santa Lucia model, not the SBT perfect-duplex calculation above. Similar temperatures can occur by coincidence; interpret ΔTm within this mismatch model.";
      results.appendChild(note);
    }

    addResultCard("Mismatch comparison (modified Santa Lucia model)", [
      ["Oligonucleotide", result.sequence],
      ["Perfect complement", result.perfect_complement],
      ["Mismatch complement", result.mismatch_complement],
      ["Perfect-complement Tm (this model)", `${result.tm_perfect_c.toFixed(2)} °C`],
      ["Mismatch-complement Tm (this model)", `${result.tm_mismatch_c.toFixed(2)} °C`],
      ["ΔTm (perfect - mismatch, this model)", `${result.delta_tm_c.toFixed(2)} °C`],
      ["Primer concentration", `${result.concentration_nm} nM`],
      ["Na+ / Mg2+ / dNTP", `${result.sodium_mm} / ${result.magnesium_mm} / ${result.dntp_mm} mM`],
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

  // Render the separate SBT estimate for the fully matched LNA-containing duplex.
  // Its title and units make the duplex type and concentration model explicit.
  function displaySbt(result) {
    const duplexName =
      result.duplex_type === "lna-lna" ? "LNA:LNA" : "LNA:DNA";
    const sbtModelName =
      result.duplex_type === "lna-lna"
        ? "standard + extended SBT"
        : "standard SBT";
    addResultCard(`Perfectly matched ${duplexName} duplex (${sbtModelName})`, [
      ["Perfect-duplex Tm (SBT)", `${result.tm_c.toFixed(2)} °C`],
      [
        "Estimated IDT OligoAnalyzer Tm",
        result.estimated_idt_tm_c === null
          ? "Not calibrated for this sequence, duplex, or buffer"
          : `${result.estimated_idt_tm_c.toFixed(2)} °C (SBT + 2.0 °C)`
      ],
      ["Complement", result.complement],
      ["Length", `${result.length} bases`],
      ["GC content", `${result.gc_percent.toFixed(1)}%`],
      ["LNA bases", result.lna_count],
      ["Oligo concentration", `${result.oligo_concentration_um} µM`],
      ["Na+ / Mg2+ / dNTP", `${result.sodium_mm} / ${result.magnesium_mm} / ${result.dntp_mm} mM`],
      ["Free Mg2+", `${result.free_magnesium_mm.toFixed(3)} mM`],
      [
        "Extended LNA:LNA hyperstabilization",
        `${result.hyperstabilization_kcal.toFixed(3)} kcal/mol`
      ]
    ]);
  }

  // Report model-specific errors without hiding another model's successful result.
  function displayModelError(title, message) {
    const error = document.createElement("p");
    error.className = "error";
    error.textContent = `${title}: ${message}`;
    results.appendChild(error);
  }

  // Coordinate loading Python, submitting the request, and displaying its JSON.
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
          displayModelError("Perfect-duplex SBT calculation", response.sbt_error);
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

  // Determine completion status from errors already rendered by the model bridge.
  function responseModelHasErrors() {
    return results.querySelector(".error") !== null;
  }

  // Apply standard or qPCR concentrations; custom values remain untouched.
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

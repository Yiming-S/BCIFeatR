// Read only the published aggregate table. All sorting uses unrounded means.
(() => {
  "use strict";

  const datasets = {
    zhou: {name: "Zhou2016", participants: 4, folds: 12},
    bnci: {name: "BNCI2014-004", participants: 9, folds: 9}
  };
  const methods = new Set([
    "logvar", "logvar_pca", "CSP", "FBCSP", "FBCSSP", "TS", "ACM_TS",
    "Riemannian", "ATM", "FB_TS", "TWSB", "RW_FBCSP", "bandpower",
    "Hjorth", "MVAR", "MSVAR", "MDM", "MF", "MSVAR_direct", "CSP_MSVAR"
  ]);
  const labels = {MSVAR: "MSVAR + LDA", MSVAR_direct: "MSVAR (direct)", CSP_MSVAR: "CSP + MSVAR"};
  const scores = {accuracy: "Accuracy", BA: "Balanced accuracy"};
  const times = {train_s: "Training", test_s: "Prediction", total_s: "Total"};
  const metrics = [...Object.keys(scores), ...Object.keys(times)];
  const name = row => labels[row.method] || row.method;

  // R write.csv() quotes text, including column names. Each result occupies one line.
  function fields(line) {
    const cells = [];
    const field = /(?:"((?:[^"]|"")*)"|([^",]*)),/gy;
    const text = line + ",";
    while (field.lastIndex < text.length) {
      const match = field.exec(text);
      if (!match) throw Error("Invalid CSV field");
      cells.push((match[1] ?? match[2]).replace(/""/g, '"'));
    }
    return cells;
  }

  function parse(csv, version) {
    if (!version) throw Error("Missing benchmark version");
    const lines = csv.trim().split(/\r?\n/);
    const header = fields(lines.shift());
    if (new Set(header).size !== header.length) throw Error("Duplicate header");
    const groups = {zhou: new Map(), bnci: new Map()};
    for (const line of lines) {
      const cells = fields(line);
      if (cells.length !== header.length) throw Error("Incomplete result");
      const get = key => cells[header.indexOf(key)];
      const method = get("method");
      const group = groups[get("dataset")];
      if (!(group instanceof Map) || !methods.has(method) || group.has(method)) {
        throw Error("Unexpected dataset or method");
      }
      if (get("version") !== version || +get("n_subjects") !== datasets[get("dataset")].participants) {
        throw Error("Unexpected version or participant count");
      }
      const row = {method};
      for (const metric of metrics) {
        for (const key of [metric, metric + "_sd"]) {
          const value = get(key);
          const n = Number(value);
          if (!value?.trim() || !Number.isFinite(n) || n < 0 ||
              (metric in scores && n > 1)) throw Error("Invalid " + key);
          row[key] = n;
        }
      }
      group.set(method, row);
    }
    if (Object.values(groups).some(group => group.size !== methods.size)) {
      throw Error("Missing method");
    }
    return groups;
  }

  function control(title, options) {
    return `<label>${title}<select class="form-select form-select-sm">
      ${Object.entries(options).map(([key, text]) =>
        `<option value="${key}">${text}</option>`).join("")}
    </select></label>`;
  }

  function cell(row, metric) {
    const score = metric in scores;
    const format = n => score ? (100 * n).toFixed(2) + "%" : n.toFixed(3);
    const bar = score ? `<span class="bench-track" aria-hidden="true">
      <span style="width:${100 * row[metric]}%"></span></span>` : "";
    return `<td class="${score ? "bench-score" : "bench-time"}">
      <span class="bench-mobile" aria-hidden="true">${scores[metric] || times[metric]}</span>
      ${format(row[metric])} <span class="bench-sd">± ${format(row[metric + "_sd"])}</span>${bar}
    </td>`;
  }

  function render(panel, data) {
    panel.innerHTML = `
      <div class="bench-controls">
        ${control("Dataset", {zhou: datasets.zhou.name, bnci: datasets.bnci.name})}
        ${control("Score", scores)}
        ${control("Sort by", {score: "Highest score", total_s: "Fastest overall",
          train_s: "Fastest training", test_s: "Fastest prediction", method: "Method name"})}
      </div>
      <p class="bench-info" role="status"></p>
      <p class="bench-key">Each cell shows the mean ± sample SD across participants.
      Times are seconds per fold. Bars show scores on a 0–100% scale.</p>
      <div class="bench-table"></div>`;
    const [dataset, metric, sort] = panel.querySelectorAll("select");

    function update() {
      const group = datasets[dataset.value];
      const key = sort.value === "score" ? metric.value : sort.value;
      const direction = key === metric.value ? -1 : 1;
      const rows = [...data[dataset.value].values()];
      rows.sort((a, b) => {
        const byName = name(a).localeCompare(name(b), "en");
        return key === "method" ? byName : direction * (a[key] - b[key]) || byName;
      });
      const summary = `${group.name} · ${group.participants} participants · ${group.folds} folds · ${rows.length} methods`;
      const order = direction === 1 ? "ascending" : "descending";
      const sorted = title => title === key ? ` aria-sort="${order}"` : "";
      panel.querySelector(".bench-info").textContent = summary;
      panel.querySelector(".bench-table").innerHTML = `
        <table>
          <caption class="visually-hidden">${summary}. Mean and sample standard deviation.</caption>
          <thead><tr>
            <th scope="col"${sorted("method")}>Method</th>
            <th scope="col"${sorted(metric.value)}>${scores[metric.value]}</th>
            ${Object.entries(times).map(([k, title]) =>
              `<th scope="col"${sorted(k)}>${title} (s)</th>`).join("")}
          </tr></thead>
          <tbody>${rows.map(row => `<tr>
            <th scope="row">${name(row)}</th>
            ${cell(row, metric.value)}
            ${Object.keys(times).map(k => cell(row, k)).join("")}
          </tr>`).join("")}</tbody>
        </table>`;
    }
    panel.addEventListener("change", update);
    update();
  }

  async function start() {
    const panel = document.getElementById("benchmark-results");
    if (!panel) return;
    const {summary: url, version} = panel.dataset;
    const link = document.createElement("a");
    link.href = url;
    link.textContent = "Download the summary CSV for both datasets";
    panel.textContent = "Loading results…";
    try {
      const response = await fetch(url);
      if (!response.ok) throw Error("HTTP " + response.status);
      render(panel, parse(await response.text(), version));
      document.getElementById("benchmark-fallback")?.setAttribute("hidden", "");
    } catch (error) {
      panel.textContent = "Interactive sorting is unavailable. The static comparison follows. ";
      console.warn("BCIFeatR benchmark", error);
    }
    panel.append(link);
  }

  if (document.readyState === "loading") document.addEventListener("DOMContentLoaded", start);
  else start();
})();

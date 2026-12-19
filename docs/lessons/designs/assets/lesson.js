"use strict";

const byId = id => document.getElementById(id);
const number = value => (Math.abs(value) < .0005 ? 0 : value).toFixed(3);
const group = row => row.A ? "Trial treatment" : row.R ? "Internal control" : "External control";

function writeRows(id, rows) {
  const body = byId(id);
  body.replaceChildren();
  for (const values of rows) {
    const row = body.insertRow();
    values.forEach((value, i) => {
      const cell = i ? row.insertCell() : document.createElement("th");
      if (!i) { cell.scope = "row"; row.append(cell); }
      cell.textContent = value;
    });
  }
}

function refreshLesson() {
  const design = document.body.dataset.design;
  let result;
  if (design === "rct") {
    const x = Number(byId("first-x").value);
    const adjustment = byId("adjustment").value;
    byId("x-value").textContent = x.toFixed(2);
    result = randomized(adjustment, x);
    byId("method").textContent = adjustment === "anova" ? "ANOVA" : "ANCOVA";
    writeRows("records", result.rows.map(row =>
      [row.id, group(row), row.x.toFixed(2), row.y.toFixed(1), number(row.weight), number(row.value)]));
  } else {
    const shift = Number(byId("shift").value);
    byId("shift-value").textContent = shift.toFixed(1);
    if (design === "ect") {
      result = externallyControlled(shift);
      byId("standardization").textContent = number(result.standardization);
      byId("correction").textContent = number(result.correction);
      writeRows("records", result.rows.map(row => [row.id, group(row), row.x.toFixed(2),
        row.y.toFixed(1), number(row.predicted), number(row.pE), number(row.value)]));
    } else {
      const model = byId("model").value;
      result = hybrid(model, shift, Number(byId("external-v").value));
      const restricted = model === "hct-r";
      byId("method").textContent = restricted ? "AIPW-R" : "AIPW-U";
      byId("control-heading").textContent = restricted ? "Common control mean" : "Hybrid control mean";
      byId("interpretation").textContent = restricted ?
        "The common control regression is refitted to both control groups when external control outcomes change. The variance ratio weights their residuals." :
        "The working control means are supplied separately. Changing the external control outcomes changes their residuals. Changing their variance also changes the internal control share and the hybrid control mean.";
      writeRows("records", result.rows.map(row => [row.id, group(row), row.x.toFixed(2),
        row.y.toFixed(1), number(row.lambda), number(row.control), number(row.value)]));
      writeRows("terms", result.terms.map(([label, value]) => [label, number(value)]));
    }
  }
  byId("estimate").textContent = number(result.estimate);
}

for (const input of document.querySelectorAll("input,select")) {
  input.addEventListener("input", refreshLesson);
}
byId("reset-example").addEventListener("click", () => {
  byId("settings").reset();
  refreshLesson();
});
refreshLesson();

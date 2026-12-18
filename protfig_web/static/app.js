// PROTFIG web client: builds the form from /api/schema, submits jobs and polls their progress.
"use strict";

const $ = (s) => document.querySelector(s);
const el = (tag, attrs = {}, ...kids) => {
  const e = document.createElement(tag);
  for (const [k, v] of Object.entries(attrs)) {
    if (k === "class") e.className = v;
    else if (k.startsWith("on")) e.addEventListener(k.slice(2), v);
    else if (v !== null && v !== undefined && v !== false) e.setAttribute(k, v === true ? "" : v);
  }
  for (const k of kids.flat()) if (k !== null && k !== undefined) e.append(k);
  return e;
};
const api = async (url, opts = {}) => {
  const r = await fetch(url, opts);
  const data = await r.json().catch(() => ({ error: `HTTP ${r.status}` }));
  if (!r.ok && !data.error) data.error = `HTTP ${r.status}`;
  return data;
};
const postJSON = (url, body) =>
  api(url, { method: "POST", headers: { "Content-Type": "application/json" }, body: JSON.stringify(body) });
const fmtSize = (n) => (n < 1024 ? `${n} B` : n < 1048576 ? `${(n / 1024).toFixed(0)} KB` : `${(n / 1048576).toFixed(1)} MB`);
const fmtTime = (t) => (t ? new Date(t * 1000).toLocaleString() : "");

const state = { schema: null, fields: {}, form: { input: "", preset: "overview", style: "", options: {} },
                current: null, logLen: 0, poll: null };
const STORE_KEY = "protfig-web-form";

// ---------- form state ----------

function saveForm() {
  try { localStorage.setItem(STORE_KEY, JSON.stringify(state.form)); } catch (e) { /* storage unavailable */ }
}
function loadSavedForm() {
  try { return JSON.parse(localStorage.getItem(STORE_KEY) || "null"); } catch (e) { return null; }
}

function setForm(form) {
  state.form = { input: form.input || "", preset: form.preset || "overview", style: form.style || "",
                 options: { ...(form.options || {}) } };
  for (const k of Object.keys(state.form.options)) if (!state.fields[k]) delete state.form.options[k];
  $("#input").value = state.form.input;
  renderPresets();
  renderOptions();
  changed();
}

let previewTimer = null;
function changed() {
  saveForm();
  clearTimeout(previewTimer);
  previewTimer = setTimeout(async () => {
    const r = await postJSON("/api/preview", state.form);
    $("#command").textContent = r.command || `protfig …   (${r.error})`;
  }, 200);
}

// ---------- presets and styles ----------

function allPresets() { return state.schema.presets.built_in; }
function currentBuiltIn() {
  const p = state.form.preset;
  const saved = state.schema.presets.saved.find((s) => s.name === p);
  return allPresets().find((b) => b.name === (saved ? saved.base : p));
}

function card(label, thumb, selected, onclick, title) {
  return el("button", { class: "card" + (selected ? " sel" : ""), type: "button", onclick, title },
    thumb ? el("img", { src: thumb, alt: "", loading: "lazy" }) : el("div", { class: "noimg" }, "no preview"),
    el("span", {}, label));
}

function renderPresets() {
  const grid = $("#presets");
  grid.replaceChildren(...allPresets().map((p) =>
    card(p.name, p.styles[0].thumb, p.name === state.form.preset, () => {
      state.form.preset = p.name; state.form.style = ""; renderPresets(); changed();
    }, p.doc)));

  const saved = state.schema.presets.saved;
  $("#saved-presets").replaceChildren(...(saved.length ? [el("span", { class: "small muted" }, "Saved:")] : []),
    ...saved.map((s) => el("button", { class: "chip" + (s.name === state.form.preset ? " sel" : ""), type: "button",
      title: s.command, onclick: () => { state.form.preset = s.name; state.form.style = ""; renderPresets(); changed(); } },
      s.name)));

  const p = currentBuiltIn();
  const isSaved = p && p.name !== state.form.preset;
  const styles = $("#styles");
  styles.replaceChildren();
  if (p && p.styles.length > 1 && !isSaved) {
    styles.append(el("div", { class: "label" }, `Style of ${p.name}:`), ...p.styles.map((s) => card(s.name || "default", s.thumb, s.name === state.form.style, () => {
      state.form.style = s.name; renderPresets(); changed();
    })));
  }
  let doc = p ? p.doc : "";
  if (p && p.partner === "required") doc += " Needs a binding partner (automatic or --partner).";
  if (p && p.kinds.length) doc += ` Works with: ${p.kinds.join(", ")}.`;
  if (isSaved) {
    const s = saved.find((x) => x.name === state.form.preset);
    doc = `Saved preset based on '${s.base}': ${s.command}. Options set below override it.`;
  }
  $("#preset-doc").textContent = doc;
}

// ---------- options ----------

function fieldInput(f) {
  const opts = state.form.options;
  const set = (v) => {
    const empty = v === "" || v === false || v === null || (Array.isArray(v) && v.every((x) => x === ""));
    if (empty || (f.default !== null && String(v) === String(f.default))) delete opts[f.dest];
    else opts[f.dest] = v;
    markChanged(f.dest);
    changed();
  };
  const val = opts[f.dest];
  const ph = f.default !== null && f.default !== undefined && f.default !== false && f.default !== "" ? `default: ${f.default}` : "";
  if (f.kind === "flag") {
    return el("input", { type: "checkbox", id: "o-" + f.dest, checked: !!val, onchange: (e) => set(e.target.checked) });
  }
  if (f.kind === "choice") {
    const s = el("select", { id: "o-" + f.dest, onchange: (e) => set(e.target.value) },
      el("option", { value: "" }, f.default !== null && f.default !== undefined ? `(default: ${f.default})` : "(default)"),
      ...f.choices.map((c) => el("option", { value: c, selected: val === c }, c)));
    return s;
  }
  if (f.kind === "pair") {
    const v = Array.isArray(val) ? val : ["", ""];
    const a = el("input", { type: "number", step: "any", placeholder: f.names[0], value: v[0] });
    const b = el("input", { type: "number", step: "any", placeholder: f.names[1], value: v[1] });
    const upd = () => set([a.value, b.value]);
    a.oninput = upd; b.oninput = upd;
    return el("div", { class: "pair" }, a, b);
  }
  if (f.kind === "list") {
    return el("textarea", { id: "o-" + f.dest, placeholder: "one per line, e.g. ray_shadows=0",
      oninput: (e) => set(e.target.value) }, val || "");
  }
  const input = el("input", { type: f.kind === "number" ? "number" : "text", step: f.numtype === "int" ? "1" : "any",
    id: "o-" + f.dest, placeholder: ph, value: val ?? "", spellcheck: "false", oninput: (e) => set(e.target.value) });
  if (f.file) {
    attachCompletion(input);
    return el("div", { class: "field-row" }, input, ...fileButtons("o-" + f.dest, true));
  }
  return input;
}

function renderOptions() {
  const box = $("#options");
  const open = new Set([...box.querySelectorAll("details[open]")].map((d) => d.dataset.title));
  box.replaceChildren(...state.schema.groups.map((g) => {
    const d = el("details", { "data-title": g.title, open: open.has(g.title) || g.title === "basic" },
      el("summary", {}, g.title, el("span", { class: "badge", hidden: true })),
      ...g.fields.map((f) => el("div", { class: "opt", "data-dest": f.dest,
        "data-search": `${f.flag} ${f.help} ${g.title}`.toLowerCase() },
        el("label", { for: "o-" + f.dest }, f.flag), fieldInput(f), el("div", { class: "help" }, f.help))));
    return d;
  }));
  for (const k of Object.keys(state.fields)) markChanged(k);
  filterOptions();
}

function markChanged(dest) {
  const row = document.querySelector(`.opt[data-dest="${dest}"]`);
  if (row) row.classList.toggle("changed", dest in state.form.options);
  const n = Object.keys(state.form.options).length;
  $("#changed-count").textContent = n ? `${n} changed` : "";
  for (const d of document.querySelectorAll("#options details")) {
    const c = d.querySelectorAll(".opt.changed").length;
    const b = d.querySelector(".badge");
    b.hidden = !c; b.textContent = c;
  }
}

function filterOptions() {
  const q = $("#opt-search").value.trim().toLowerCase();
  for (const d of document.querySelectorAll("#options details")) {
    let any = false;
    for (const row of d.querySelectorAll(".opt")) {
      const show = !q || q.split(/\s+/).every((w) => row.dataset.search.includes(w));
      row.hidden = !show; any ||= show;
    }
    d.hidden = !any;
    if (q && any) d.open = true;
  }
}

// ---------- files: upload and server browser ----------

// Same computer (local): one chooser, the file browser, which keeps real paths (no copies) in the
// command. Server elsewhere (remote, e.g. HPC through a tunnel): files may be on either side.
function fileButtons(target, small) {
  const cls = "btn" + (small ? " small" : "");
  if (!state.schema.remote) {
    return [el("button", { class: cls, type: "button", "data-browse": target }, "Choose file…")];
  }
  return [
    el("button", { class: cls, type: "button", "data-upload": target,
      title: "Send a file from this computer to the server" }, "From my computer…"),
    el("button", { class: cls, type: "button", "data-browse": target,
      title: `Pick a file on the server (${state.schema.host}); nothing is copied` }, "On the server…"),
  ];
}

let uploadTarget = null;
function setTarget(id, value) {
  const input = document.getElementById(id);
  input.value = value;
  input.dispatchEvent(new Event("input"));
}

async function uploadFile(file) {
  const fd = new FormData();
  fd.append("file", file);
  showError(`Uploading ${file.name}…`);
  const r = await api("/api/upload", { method: "POST", body: fd });
  if (r.error) return showError(`Upload failed: ${r.error}`);
  showError(null);
  setTarget(uploadTarget, r.path);
}

// Enter in the Structure field: confirm that a typed path is a file on the server (PDB codes are downloaded)
async function checkInput() {
  const v = $("#input").value.trim();
  const status = $("#input-status");
  if (!v) { status.textContent = ""; return; }
  // same order as protfig (core._load_structure): an existing file first, then a PDB code (digit + 3 characters)
  const r = await api("/api/browse?path=" + encodeURIComponent(v));
  if (r.file) { status.textContent = `Found ${r.file.path} (${fmtSize(r.file.size)}).`; return; }
  if (!r.error) { status.textContent = `${r.path} is a folder: choose a file in it.`; return; }
  if (/^[0-9][A-Za-z0-9]{3}$/.test(v)) { status.textContent = `PDB code ${v.toUpperCase()}: it will be downloaded.`; return; }
  status.textContent = `Not a file on the server, nor a PDB code (4 characters starting with a digit): ${v}`;
}
$("#input")?.addEventListener("input", () => { const s = $("#input-status"); if (s) s.textContent = ""; });

// The server file browser: breadcrumbs, Home / Start folder, folders first, icons, filter.
let browseTarget = null;
let browseData = null;  // the folder on screen, as /api/browse returned it
const FILE_TYPES = { pdb: "PDB", ent: "PDB", cif: "CIF", mmcif: "CIF", pse: "PSE", ccp4: "MAP", map: "MAP", mrc: "MAP", txt: "TXT" };
const FOLDER_SVG = '<svg class="br-icon folder" viewBox="0 0 24 24" aria-hidden="true"><path fill="currentColor" ' +
  'd="M2.5 6.5A1.5 1.5 0 0 1 4 5h5l2 2.2h9A1.5 1.5 0 0 1 21.5 8.7v9.8A1.5 1.5 0 0 1 20 20H4a1.5 1.5 0 0 1-1.5-1.5z"/></svg>';
const FILE_SVG = '<svg class="br-icon file" viewBox="0 0 24 24" aria-hidden="true"><path fill="none" stroke="currentColor" ' +
  'stroke-width="1.4" stroke-linejoin="round" d="M5.5 2.5h9l4 4v15h-13z M14.5 2.5v4h4"/></svg>';

function fileType(name) {
  const n = name.toLowerCase();
  return FILE_TYPES[n.replace(/\.gz$/, "").split(".").pop()] || (n.endsWith(".gz") ? "GZ" : "FILE");
}
function brIcon(isDir, name) {
  const s = document.createElement("span");
  s.innerHTML = isDir ? FOLDER_SVG : FILE_SVG;
  return s.firstElementChild;
}
const joinPath = (dir, name) => (dir.endsWith("/") ? dir + name : dir + "/" + name);
const fmtDate = (t) => (t ? new Date(t * 1000).toLocaleDateString(undefined, { year: "numeric", month: "short", day: "numeric" }) : "");

function chooseFile(path) {
  setTarget(browseTarget, path);
  $("#browser").close();
}

// pick=true (Enter or Go on a typed path): a path to a file selects that file instead of listing its folder
async function browse(path, pick = false) {
  const r = await api("/api/browse?path=" + encodeURIComponent(path || ""));
  if (r.error) { $("#br-list").replaceChildren(el("li", { class: "msg" }, r.error)); return; }
  if (pick && r.file) { chooseFile(r.file.path); return; }
  browseData = r;
  $("#br-path").value = r.path;
  $("#br-filter").value = "";
  $("#br-crumbs").replaceChildren(...r.crumbs.flatMap((c, i) => [
    i ? el("span", { class: "sep", "aria-hidden": "true" }, "›") : null,
    el("button", { type: "button", title: c.path, onclick: () => browse(c.path) }, c.name),
  ]).filter(Boolean));
  renderBrowse();
  $("#br-list").scrollTop = 0;
}

function browseRows() {
  const r = browseData;
  const q = $("#br-filter").value.trim().toLowerCase();
  const match = (name) => !q || name.toLowerCase().includes(q);
  return [...r.dirs.filter(match).map((name) => ({ dir: true, name })),
          ...r.files.filter((f) => match(f.name)).map((f) => ({ dir: false, ...f }))];
}

function openRow(row) {
  const path = joinPath(browseData.path, row.name);
  if (row.dir) browse(path); else chooseFile(path);
}

function renderBrowse() {
  if (!browseData) return;
  const rows = browseRows();
  const q = $("#br-filter").value.trim();
  $("#br-list").replaceChildren(...rows.map((row) => el("li", {
      class: row.dir ? "dir" : "file", tabindex: "0", title: row.dir ? "Open this folder" : "Choose this file",
      onclick: () => openRow(row),
      onkeydown: (e) => { if (e.key === "Enter") { e.preventDefault(); openRow(row); } } },
    brIcon(row.dir, row.name),
    el("span", { class: "name" }, row.name, row.dir ? null : el("span", { class: "type" }, fileType(row.name))),
    el("span", { class: "meta size" }, row.dir ? "Folder" : fmtSize(row.size)),
    el("span", { class: "meta date" }, row.dir ? "" : fmtDate(row.mtime)))));
  if (!rows.length) {
    $("#br-list").append(el("li", { class: "msg" }, q ? `Nothing in this folder matches “${q}”.`
      : "This folder has no subfolders or files PROTFIG can use."));
  }
  const n = browseData.other;
  $("#br-other").textContent = n ? `${n} other file${n > 1 ? "s" : ""} not shown (not a structure, session, map or text file).` : "";
}

// ---------- Tab completion of paths, like a shell ----------
// With text in the field and the cursor at its end: one match completes (folders get a "/"), several
// complete their common start and a second Tab lists them. With no match, a word that is not a path
// (e.g. a PDB code) moves on to the next field at once; a path blinks once, and a second Tab moves on.
// An empty field, Shift+Tab or a cursor inside the text: Tab moves to the next field as usual.

const looksLikePath = (v) => v.includes("/") || v.startsWith("~") || v.startsWith(".");
let completeList = null;  // { input, ul, items, active }

function focusNext(from) {
  const scope = from.closest("dialog") || document;
  const els = [...scope.querySelectorAll("input, select, textarea, button, a[href], summary, [tabindex]")]
    .filter((e) => !e.disabled && e.tabIndex >= 0 && e.getClientRects().length && !e.closest("[hidden]"));
  const i = els.indexOf(from);
  if (i >= 0 && i + 1 < els.length) els[i + 1].focus();
}

function setPathValue(input, value) {
  input.value = value;
  input.setSelectionRange(value.length, value.length);
  input.dispatchEvent(new Event("input"));
}

function closeCompleteList() {
  if (completeList) { completeList.ul.remove(); completeList = null; }
}
// the list is placed under its field when shown: close it if the page or the dialog scrolls
document.addEventListener("scroll", (e) => { if (completeList && !completeList.ul.contains(e.target)) closeCompleteList(); }, true);

function showCompleteList(input, r) {
  closeCompleteList();
  const box = input.getBoundingClientRect();
  const ul = el("ul", { class: "complete-list", role: "listbox" });
  ul.style.left = `${box.left}px`; ul.style.top = `${box.bottom + 2}px`; ul.style.width = `${Math.max(box.width, 260)}px`;
  const items = r.matches.map((m, i) => el("li", { role: "option", class: m.dir ? "dir" : "",
      onmousedown: (e) => { e.preventDefault(); pickCompletion(i); } },
    m.dir ? m.name + "/" : m.name));
  ul.append(...items);
  if (r.more) ul.append(el("li", { class: "more" }, `…and ${r.more} more: type more letters`));
  (input.closest("dialog") || document.body).append(ul);  // inside a modal dialog, or it would be inert
  completeList = { input, ul, items, active: -1, r };
}

function moveCompletion(step) {
  const c = completeList;
  if (!c || !c.items.length) return;
  if (c.active >= 0) c.items[c.active].classList.remove("active");
  c.active = (c.active + step + c.items.length) % c.items.length;
  c.items[c.active].classList.add("active");
  c.items[c.active].scrollIntoView({ block: "nearest" });
}

function pickCompletion(i) {
  const c = completeList;
  const m = c.r.matches[i];
  setPathValue(c.input, c.r.dir_text + m.name + (m.dir ? "/" : ""));
  closeCompleteList();
  c.input.focus();
}

function commonStart(names) {
  let p = names[0] || "";
  for (const n of names) while (!n.startsWith(p)) p = p.slice(0, -1);
  return p;
}

function blink(input) {
  input.classList.remove("nomatch");
  void input.offsetWidth;  // restart the animation
  input.classList.add("nomatch");
}

async function completePath(input, pathLike) {
  const v = input.value;
  const r = await api("/api/complete?path=" + encodeURIComponent(v));
  if (input.value !== v) return;  // the user typed meanwhile
  const partial = v.slice(r.dir_text.length);
  const names = (r.matches || []).map((m) => m.name);
  if (names.length === 1) {
    const m = r.matches[0];
    setPathValue(input, r.dir_text + m.name + (m.dir ? "/" : ""));
    input.dataset.tabState = "";
  } else if (names.length > 1) {
    const common = commonStart(names);
    if (common.length > partial.length) { setPathValue(input, r.dir_text + common); input.dataset.tabState = ""; }
    else if (input.dataset.tabState === "listed" && completeList) { closeCompleteList(); input.dataset.tabState = ""; focusNext(input); }
    else { showCompleteList(input, r); input.dataset.tabState = "listed"; }
  } else if (!pathLike || input.dataset.tabState === "nomatch") {
    input.dataset.tabState = ""; focusNext(input);  // second Tab with nothing to complete: move on
  } else {
    blink(input); input.dataset.tabState = "nomatch";
  }
}

function attachCompletion(input) {
  input.setAttribute("autocomplete", "off");
  input.addEventListener("animationend", () => input.classList.remove("nomatch"));
  input.addEventListener("input", () => { input.dataset.tabState = ""; if (completeList?.input === input) closeCompleteList(); });
  input.addEventListener("blur", () => { if (completeList?.input === input) closeCompleteList(); });
  input.addEventListener("keydown", (e) => {
    const listOpen = completeList?.input === input;
    if (listOpen && (e.key === "ArrowDown" || e.key === "ArrowUp")) {
      e.preventDefault(); moveCompletion(e.key === "ArrowDown" ? 1 : -1); return;
    }
    if (listOpen && e.key === "Enter" && completeList.active >= 0) {
      e.preventDefault(); e.stopImmediatePropagation(); pickCompletion(completeList.active); return;
    }
    if (listOpen && e.key === "Escape") { e.preventDefault(); e.stopPropagation(); closeCompleteList(); return; }
    if (e.key !== "Tab" || e.shiftKey || e.ctrlKey || e.altKey || e.metaKey) return;
    const atEnd = input.selectionStart === input.value.length && input.selectionEnd === input.value.length;
    if (!input.value || !atEnd) return;  // ordinary Tab: next field
    e.preventDefault();  // decided after asking the server: complete, or move on with focusNext
    completePath(input, looksLikePath(input.value));
  });
}

// ---------- jobs ----------

function showError(msg) {
  const e = $("#form-error");
  e.hidden = !msg; e.textContent = msg || "";
}

async function submit(draft, form = state.form) {
  showError(null);
  const r = await postJSON("/api/jobs", { ...form, draft });
  if (r.error) return showError(r.error);
  watch(r.id);
  refreshHistory();
}

function watch(id) {
  clearTimeout(state.poll);
  state.current = id; state.logLen = 0;
  $("#current").hidden = false;
  $("#cur-log").textContent = "";
  $("#cur-image").replaceChildren(el("div", { class: "spinner" }, "Rendering…"));
  $("#cur-files").replaceChildren();
  $("#cur-zip").hidden = true;
  $("#cur-full").hidden = true;
  $("#cur-note").textContent = "";
  $("#cur-log-box").open = false;
  poll();
}

async function poll() {
  const id = state.current;
  const j = await api(`/api/jobs/${id}?since=${state.logLen}`);
  if (id !== state.current || j.error) return;
  if (j.log.length) {
    $("#cur-log").textContent += j.log.join("\n") + "\n";
    $("#cur-log").scrollTop = 1e9;
  }
  state.logLen = j.log_len;
  const pill = $("#cur-status");
  pill.className = "pill " + j.status; pill.textContent = j.status;
  const t = j.finished && j.started ? `${(j.finished - j.started).toFixed(1)} s` : fmtTime(j.created);
  $("#cur-time").textContent = t;
  const active = j.status === "queued" || j.status === "running";
  $("#cur-cancel").hidden = !active;
  // saved figures get a link (#job=...); previews are temporary
  history.replaceState(null, "", j.preview ? location.pathname : "#job=" + id);
  $("#cur-note").textContent = j.preview ? "Draft preview, not saved: the next preview replaces it." : "";
  if (active) { state.poll = setTimeout(poll, 700); return; }

  $("#cur-image").replaceChildren(j.image ? el("a", { href: j.image, target: "_blank" },
    el("img", { src: j.image + "?t=" + Date.now(), alt: "figure" })) : el("div", { class: "spinner" },
    j.status === "done" ? "No image (see the files below)."
      : ($("#cur-log").textContent.split("\n").reverse().find((l) => l.startsWith("ERROR")) || "No figure: see the log.")));
  const files = j.preview ? [] : (j.files || []);
  $("#cur-files").replaceChildren(...files.map((f) => el("li", {},
    el("a", { href: f.url + "?download=1" }, f.name), " ", el("span", { class: "muted" }, fmtSize(f.size)))));
  const zip = $("#cur-zip");
  zip.hidden = !files.length; zip.href = `/api/jobs/${id}/zip`;
  const full = $("#cur-full");
  full.hidden = !(j.preview && j.status === "done");
  full.onclick = () => submit(false, j.form);  // exactly the settings of this preview
  if (j.status !== "done") $("#cur-log-box").open = true;
  if (j.argv.includes("--save_preset")) reloadPresets();
  refreshHistory();
}

async function refreshHistory() {
  const jobs = await api("/api/jobs");
  if (!Array.isArray(jobs)) return;
  $("#history").replaceChildren(...jobs.map((j) => el("li", {},
    el("span", { class: "pill " + j.status }, j.status),
    el("span", { class: "cmd", title: j.command + "\n" + fmtTime(j.created), onclick: () => watch(j.id) },
      j.command.replace(/^protfig /, "")),
    el("button", { class: "btn small", type: "button", title: "Put these settings back in the form",
      onclick: () => { if (j.form && j.form.preset) setForm(j.form); } }, "Reuse"),
    el("button", { class: "btn small", type: "button", title: "Delete this job and its files",
      disabled: j.status === "queued" || j.status === "running",
      onclick: async () => {
        if (!confirm("Delete this job and its files?")) return;
        await api(`/api/jobs/${j.id}`, { method: "DELETE" });
        if (state.current === j.id) $("#current").hidden = true;
        refreshHistory();
      } }, "Delete"))));
  if (!jobs.length) $("#history").append(el("li", { class: "muted" }, "No figures yet."));
}

async function reloadPresets() {
  state.schema.presets = await api("/api/presets");
  renderPresets();
}

// ---------- start ----------

async function init() {
  state.schema = await api("/api/schema");
  if (state.schema.error) { document.body.textContent = state.schema.error; return; }
  for (const g of state.schema.groups) for (const f of g.fields) state.fields[f.dest] = f;
  $("#hostinfo").textContent = `${state.schema.host} · relative paths from ${state.schema.launch_dir}`;
  $("#input-buttons").replaceChildren(...fileButtons("input", false));
  $("#br-title").textContent = state.schema.remote ? `Files on the server (${state.schema.host})` : "Files";
  if (state.schema.remote) $("#input").placeholder = "PDB code (e.g. 1BRS) or a file path on the server";
  setForm(loadSavedForm() || state.form);

  $("#input").addEventListener("input", (e) => { state.form.input = e.target.value; changed(); });
  $("#opt-search").addEventListener("input", filterOptions);
  $("#reset-opts").addEventListener("click", () => { state.form.options = {}; renderOptions(); changed(); });
  $("#run-draft").addEventListener("click", () => submit(true));
  $("#run-full").addEventListener("click", () => submit(false));
  $("#cur-cancel").addEventListener("click", () => api(`/api/jobs/${state.current}/cancel`, { method: "POST" }));
  $("#copy-cmd").addEventListener("click", () => navigator.clipboard?.writeText($("#command").textContent));
  $("#file-picker").addEventListener("change", (e) => { if (e.target.files[0]) uploadFile(e.target.files[0]); e.target.value = ""; });
  // "?" help icons: click or tap toggles the text (no hover on touch screens); Escape or a click elsewhere closes
  document.addEventListener("click", (e) => {
    const h = e.target.closest(".help");
    for (const o of document.querySelectorAll(".help.open")) if (o !== h) { o.classList.remove("open"); o.setAttribute("aria-expanded", "false"); }
    if (h && !e.target.closest(".tip")) { const on = h.classList.toggle("open"); h.setAttribute("aria-expanded", String(on)); }
  });
  document.addEventListener("keydown", (e) => {  // Escape hides it even while focused or hovered
    if (e.key !== "Escape") return;
    for (const o of document.querySelectorAll(".help")) {
      if (o.classList.contains("open") || o.matches(":focus, :hover")) o.classList.add("dismissed");
      o.classList.remove("open"); o.setAttribute("aria-expanded", "false");
    }
  });
  for (const h of document.querySelectorAll(".help")) {  // until focus or the mouse leaves it
    h.addEventListener("blur", () => h.classList.remove("dismissed"));
    h.addEventListener("mouseleave", () => { if (document.activeElement !== h) h.classList.remove("dismissed"); });
    h.addEventListener("click", () => h.classList.remove("dismissed"));
  }
  attachCompletion($("#input"));  // before the Enter handlers below, so Enter can pick from the list
  attachCompletion($("#br-path"));
  $("#input").addEventListener("keydown", (e) => { if (e.key === "Enter") { e.preventDefault(); checkInput(); } });
  $("#br-go").addEventListener("click", () => browse($("#br-path").value, true));
  $("#br-path").addEventListener("keydown", (e) => { if (e.key === "Enter") { e.preventDefault(); browse(e.target.value, true); } });
  $("#br-home").addEventListener("click", () => browse("~"));
  $("#br-start").addEventListener("click", () => browse(""));
  $("#br-filter").addEventListener("input", renderBrowse);
  $("#br-filter").addEventListener("keydown", (e) => {  // Enter: open the only match
    if (e.key !== "Enter") return;
    e.preventDefault();
    const rows = browseRows();
    if (rows.length === 1) openRow(rows[0]);
  });
  document.addEventListener("click", (e) => {
    const up = e.target.closest("[data-upload]");
    if (up) { uploadTarget = up.dataset.upload; $("#file-picker").click(); }
    const br = e.target.closest("[data-browse]");
    if (br) {
      browseTarget = br.dataset.browse;
      const cur = document.getElementById(browseTarget).value;
      browse(cur.includes("/") ? cur : "");  // start next to the current file, or in the start folder
      $("#browser").showModal();
      $("#br-filter").focus();
    }
  });
  refreshHistory();
  const m = location.hash.match(/job=([\w-]+)/);
  if (m) watch(m[1]);
}
init();

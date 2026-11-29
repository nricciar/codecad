import { EditorState } from "@codemirror/state";
import { EditorView, keymap, hoverTooltip } from "@codemirror/view";
import { basicSetup } from "codemirror";
import { rust } from "@codemirror/lang-rust";
import { oneDark } from "@codemirror/theme-one-dark";
import { autocompletion, snippetCompletion } from "@codemirror/autocomplete";
import { setDiagnostics, lintGutter } from "@codemirror/lint";

import * as THREE from "three";
import { OrbitControls } from "three/addons/controls/OrbitControls.js";

let editorView = null;
let apiDocs = [];
let apiDocsByName = new Map();
let liveFaceNames = [];
let suppressChange = false;

let vpState = null;

// =========================================================================
// Dedicated WASM Web Worker Manager (latest-wins coalescing + cancel)
// =========================================================================

let worker = null;
let workerReady = false;
let evalInFlight = false;
let pendingEval = null;
let pendingExports = [];
let nextJobId = 1;

let workerCallbacks = {
  onBusyChange: null,
  onEvalDone: null,
  onExportDone: null,
};

function spawnWorker() {
  if (worker) {
    try {
      worker.terminate();
    } catch {}
  }
  workerReady = false;
  evalInFlight = false;

  const url = new URL("cad-worker_loader.js", import.meta.url);
  worker = new Worker(url);

  worker.onmessage = (ev) => {
    const msg = ev.data || {};

    if (msg.kind === "ready") {
      workerReady = true;
      flushWorkerQueue();
      return;
    }

    if (msg.kind === "evalResult") {
      evalInFlight = false;

      // Apply diagnostics and live face names right away
      setEditorDiagnostics(msg.diagnosticsJson);
      if (msg.ok) {
        setLiveFaceNames(msg.faceNamesJson);
        if (vpState) {
          vpState.updateParts(msg.parts, !!msg.autoFit);
        }
      }

      if (workerCallbacks.onEvalDone) {
        workerCallbacks.onEvalDone(
          !!msg.ok,
          msg.evalMs || 0,
          msg.diagnosticsJson || "[]",
          msg.logsJson || "[]",
          msg.faceNamesJson || "[]",
          msg.statsJson || "{}"
        );
      }

      // Immediately run any coalesced edit that arrived while we were busy
      flushWorkerQueue();
      if (!evalInFlight && workerCallbacks.onBusyChange) {
        workerCallbacks.onBusyChange(false);
      }
      return;
    }

    if (msg.kind === "exportResult") {
      if (workerCallbacks.onExportDone) {
        workerCallbacks.onExportDone(
          !!msg.ok,
          msg.filename || "model.step",
          msg.mime || "text/plain",
          msg.content || "",
          msg.error || ""
        );
      }
      return;
    }
  };

  worker.onerror = (err) => {
    console.error("CodeCAD worker error:", err);
    evalInFlight = false;
    if (workerCallbacks.onBusyChange) workerCallbacks.onBusyChange(false);
    // Recover automatically by respawning a clean worker
    spawnWorker();
  };
}

function flushWorkerQueue() {
  if (!workerReady || !worker) return;

  while (pendingExports.length > 0) {
    const exp = pendingExports.shift();
    worker.postMessage(exp);
  }

  if (!evalInFlight && pendingEval) {
    const job = pendingEval;
    pendingEval = null;
    evalInFlight = true;
    if (workerCallbacks.onBusyChange) workerCallbacks.onBusyChange(true);
    worker.postMessage({
      kind: "eval",
      id: nextJobId++,
      script: job.script,
      quality: job.quality,
      autoFit: job.autoFit,
    });
  }
}

function initWorker(onBusyChange, onEvalDone, onExportDone) {
  workerCallbacks = { onBusyChange, onEvalDone, onExportDone };
  if (!worker) {
    spawnWorker();
  } else {
    flushWorkerQueue();
  }
}

function requestEval(script, quality, autoFit) {
  // Latest-wins: overwrite any queued build instead of piling up a backlog
  pendingEval = {
    script,
    quality,
    autoFit: !!autoFit || (pendingEval ? pendingEval.autoFit : false),
  };
  if (workerCallbacks.onBusyChange) workerCallbacks.onBusyChange(true);
  flushWorkerQueue();
}

function cancelEval() {
  pendingEval = null;
  if (evalInFlight) {
    spawnWorker();
  }
  if (workerCallbacks.onBusyChange) workerCallbacks.onBusyChange(false);
}

function requestExportStep(script, filename) {
  pendingExports.push({
    kind: "export_step",
    id: nextJobId++,
    script,
    filename,
  });
  flushWorkerQueue();
}

function requestExportStl(script, quality, filename) {
  pendingExports.push({
    kind: "export_stl",
    id: nextJobId++,
    script,
    quality,
    filename,
  });
  flushWorkerQueue();
}

// Start booting the WASM worker immediately while the page initializes
spawnWorker();

// =========================================================================
// CodeMirror 6 Editor
// =========================================================================

let fnReturnMap = new Map();
let methodReturnMap = new Map(); // "Type.method" -> returnType

function buildDocsIndex(docs) {
  apiDocs = docs || [];
  apiDocsByName = new Map();
  fnReturnMap = new Map();
  methodReturnMap = new Map();

  for (const d of apiDocs) {
    if (!apiDocsByName.has(d.name)) {
      apiDocsByName.set(d.name, []);
    }
    apiDocsByName.get(d.name).push(d);

    if (d.kind === "function" && d.returns && d.returns !== "()") {
      fnReturnMap.set(d.name, d.returns);
    } else if (d.kind === "method" && d.receiver && d.returns) {
      methodReturnMap.set(`${d.receiver}.${d.name}`, d.returns);
    }
  }
}

// =========================================================================
// Lightweight Type Inference for Smart `.` Completion
// =========================================================================

// Skip balanced (...) or [...] backwards from index `i` (pointing at closing delim).
function skipBalancedBack(text, i) {
  const close = text[i];
  const open = close === ")" ? "(" : "[";
  let depth = 1;
  let inStr = false;
  i--;
  while (i >= 0 && depth > 0) {
    const ch = text[i];
    if (ch === '"' && text[i - 1] !== "\\") {
      inStr = !inStr;
    } else if (!inStr) {
      if (ch === close) depth++;
      else if (ch === open) depth--;
    }
    i--;
  }
  return i;
}

// Extract the chain ending right before `endPos`, e.g.:
//   `rect(60, 40).extrude(8, "p")` -> [{kind:"call", name:"rect"}, {kind:"call", name:"extrude"}]
//   `(plate - bore)`               -> [{kind:"group", text:"plate - bore"}]
//   `plate`                        -> [{kind:"ident", name:"plate"}]
function parseChainBefore(text, endPos) {
  const chain = [];
  let i = endPos - 1;

  while (i >= 0) {
    while (i >= 0 && /\s/.test(text[i])) i--;
    if (i < 0) break;

    if (text[i] === ")") {
      const openIdx = skipBalancedBack(text, i) + 1;
      const inner = text.slice(openIdx + 1, i);
      let j = openIdx - 1;
      while (j >= 0 && /\s/.test(text[j])) j--;

      // Check if an identifier precedes `(...)` -> function or method call
      let idEnd = j + 1;
      while (j >= 0 && /[a-zA-Z0-9_]/.test(text[j])) j--;
      const name = text.slice(j + 1, idEnd);

      if (name && /^[a-zA-Z_]/.test(name)) {
        chain.unshift({ kind: "call", name });
        i = j;
      } else {
        // Parenthesized expression like `(plate - bore)`
        chain.unshift({ kind: "group", text: inner });
        break;
      }
    } else if (/[a-zA-Z0-9_]/.test(text[i])) {
      const idEnd = i + 1;
      while (i >= 0 && /[a-zA-Z0-9_]/.test(text[i])) i--;
      const name = text.slice(i + 1, idEnd);
      if (name && /^[a-zA-Z_]/.test(name)) {
        chain.unshift({ kind: "ident", name });
      } else {
        break;
      }
    } else {
      break;
    }

    // Continue walking left only if preceded by `.`
    while (i >= 0 && /\s/.test(text[i])) i--;
    if (i >= 0 && text[i] === ".") {
      i--;
    } else {
      break;
    }
  }
  return chain;
}

function inferExprType(exprText, varTypes, fnTypes, depth = 0) {
  if (depth > 4) return null;
  const trimmed = exprText.trim();
  if (!trimmed) return null;

  // Try parsing as a direct chain first
  const chain = parseChainBefore(trimmed, trimmed.length);
  const t = inferChainType(chain, varTypes, fnTypes, depth + 1);
  if (t) return t;

  // Fallback: boolean expression between solids (`a - b`, `a + b`, `a & b`)
  const parts = trimmed.split(/\s*[+\-&]\s*/);
  if (parts.length > 1) {
    for (const part of parts) {
      const pt = inferExprType(part, varTypes, fnTypes, depth + 1);
      if (pt === "Solid" || pt === "Vec2" || pt === "Vec3") return pt;
    }
  }
  return null;
}

function inferChainType(chain, varTypes, fnTypes, depth = 0) {
  if (!chain || chain.length === 0) return null;
  let cur = null;

  for (let k = 0; k < chain.length; k++) {
    const seg = chain[k];
    if (k === 0) {
      if (seg.kind === "call") {
        cur = fnTypes.get(seg.name) || null;
      } else if (seg.kind === "ident") {
        cur = varTypes.get(seg.name) || null;
      } else if (seg.kind === "group") {
        cur = inferExprType(seg.text, varTypes, fnTypes, depth + 1);
      }
    } else {
      if (seg.kind === "call" || seg.kind === "ident") {
        if (cur && methodReturnMap.has(`${cur}.${seg.name}`)) {
          cur = methodReturnMap.get(`${cur}.${seg.name}`);
        } else {
          // If only one method of this name exists globally, infer its return type
          const matching = apiDocs.filter((d) => d.kind === "method" && d.name === seg.name);
          const uniqueRets = [...new Set(matching.map((d) => d.returns))];
          cur = uniqueRets.length === 1 ? uniqueRets[0] : null;
        }
      }
    }
    if (!cur) return null;
  }
  return cur;
}

// Collect `let x = ...;` and user `fn f(...)` types above the cursor
function collectScopeTypes(docText, cursorPos) {
  const before = docText.slice(0, cursorPos);
  const varTypes = new Map();
  const fnTypes = new Map(fnReturnMap);

  // Also infer user-defined functions like `fn disc(...) { circle(...).extrude(...) }`
  const fnRegex = /\bfn\s+([a-zA-Z_][a-zA-Z0-9_]*)\s*\([^)]*\)\s*\{([^}]*)\}/g;
  let m;
  while ((m = fnRegex.exec(before)) !== null) {
    const fnName = m[1];
    const body = m[2].trim();
    const lines = body.split(/;|\n/).map((s) => s.trim()).filter(Boolean);
    const last = lines[lines.length - 1];
    if (last) {
      const ret = inferExprType(last, varTypes, fnTypes);
      if (ret) fnTypes.set(fnName, ret);
    }
  }

  // Scan `let name = expr;` (supporting multi-line chained statements up to `;`)
  const letRegex = /\blet\s+([a-zA-Z_][a-zA-Z0-9_]*)\s*=\s*([^;]+);/g;
  while ((m = letRegex.exec(before)) !== null) {
    const varName = m[1];
    const rhs = m[2].trim();
    const t = inferExprType(rhs, varTypes, fnTypes);
    if (t) {
      varTypes.set(varName, t);
    }
  }

  return { varTypes, fnTypes };
}

function makeDocCompletion(d, showReceiverInDetail) {
  const params = d.param_names || [];
  let template;
  if (params.length === 0) {
    template = `${d.name}()`;
  } else {
    const args = params
      .map((p) => (p === "tag" || p === "name" || p === "color" ? `"\${${p}}"` : `\${${p}}`))
      .join(", ");
    template = `${d.name}(${args})`;
  }

  // Clean compact detail string right next to the completion label
  const parenPart = d.signature.includes("(")
    ? d.signature.slice(d.signature.indexOf("("))
    : d.signature;
  const detail = showReceiverInDetail && d.receiver
    ? `[${d.receiver}] ${parenPart}`
    : parenPart;

  return snippetCompletion(template, {
    label: d.name,
    type: d.kind === "method" ? "method" : "function",
    detail,
    info: d.doc || d.signature,
    boost: d.kind === "method" ? 10 : 5,
  });
}

function cadCompleter(context) {
  // 1. Inside double quotes -> autocomplete live springrep face names immediately on `"`!
  const beforeQuote = context.matchBefore(/"[a-zA-Z0-9_.\-]*$/);
  if (beforeQuote && liveFaceNames.length > 0) {
    return {
      from: beforeQuote.from + 1,
      validFor: /^[a-zA-Z0-9_.\-]*$/,
      options: liveFaceNames.map((name) => ({
        label: name,
        type: "property",
        detail: "face",
        info: "Live B-rep face name from current model",
      })),
    };
  }

  // 2. Method completion right after `.` (triggers IMMEDIATELY on typing `.`, even with 0 chars after!)
  const afterDot = context.matchBefore(/\.[a-zA-Z0-9_]*$/);
  if (afterDot) {
    const docText = context.state.doc.toString();
    const dotPos = afterDot.from;

    // Don't trigger method completion when typing a decimal number like `10.` or range `0..`
    const beforeDot = docText.slice(Math.max(0, dotPos - 32), dotPos);
    if (/(^|[^a-zA-Z0-9_])\d+$/.test(beforeDot) || beforeDot.endsWith(".")) {
      return null;
    }

    const { varTypes, fnTypes } = collectScopeTypes(docText, dotPos);
    const chain = parseChainBefore(docText, dotPos);
    const recvType = inferChainType(chain, varTypes, fnTypes);

    let methods = apiDocs.filter((d) => d.kind === "method");
    if (recvType) {
      const typed = methods.filter((d) => d.receiver === recvType);
      if (typed.length > 0) {
        methods = typed;
      }
    }

    // Deduplicate overloaded method names while keeping the shortest / most ergonomic signature first
    const byName = new Map();
    for (const m of methods) {
      const prev = byName.get(m.name);
      if (!prev || (m.param_names || []).length < (prev.param_names || []).length) {
        byName.set(m.name, m);
      }
    }

    return {
      from: dotPos + 1,
      validFor: /^[a-zA-Z0-9_]*$/,
      options: [...byName.values()].map((d) => makeDocCompletion(d, !recvType)),
    };
  }

  // 3. Global functions + local `let` variables + Rhai keywords
  const word = context.matchBefore(/[a-zA-Z_][a-zA-Z0-9_]*$/);
  if (!word || (word.from === word.to && !context.explicit)) return null;

  const docText = context.state.doc.toString();
  const { varTypes } = collectScopeTypes(docText, word.from);

  const opts = [];

  // Local variables first
  for (const [vname, vtype] of varTypes.entries()) {
    opts.push({
      label: vname,
      type: "variable",
      detail: vtype,
      boost: 15,
    });
  }

  // Global functions (deduplicated to cleanest overload, keeping all docs accessible on hover)
  const fnByName = new Map();
  for (const d of apiDocs) {
    if (d.kind !== "function") continue;
    const prev = fnByName.get(d.name);
    if (!prev || (d.param_names || []).length < (prev.param_names || []).length) {
      fnByName.set(d.name, d);
    }
  }
  for (const d of fnByName.values()) {
    opts.push(makeDocCompletion(d, false));
  }

  const keywords = ["let", "fn", "for", "in", "if", "else", "while", "return", "true", "false"];
  for (const kw of keywords) {
    opts.push({ label: kw, type: "keyword", boost: -5 });
  }

  return {
    from: word.from,
    validFor: /^[a-zA-Z0-9_]*$/,
    options: opts,
  };
}

const cadHoverTooltip = hoverTooltip((view, pos) => {
  const { from, to, text } = view.state.doc.lineAt(pos);
  let start = pos;
  let end = pos;
  while (start > from && /[a-zA-Z0-9_]/.test(text[start - from - 1])) start--;
  while (end < to && /[a-zA-Z0-9_]/.test(text[end - from])) end++;
  if (start === end) return null;

  const word = text.slice(start - from, end - from);
  const matches = apiDocsByName.get(word);
  if (!matches || matches.length === 0) return null;

  return {
    pos: start,
    end,
    above: true,
    create() {
      const dom = document.createElement("div");
      dom.className = "cm-tooltip-cad";
      for (const m of matches.slice(0, 3)) {
        const sig = document.createElement("div");
        sig.className = "sig";
        sig.textContent = m.signature;
        dom.appendChild(sig);
        if (m.doc) {
          const desc = document.createElement("div");
          desc.className = "desc";
          desc.textContent = m.doc;
          dom.appendChild(desc);
        }
      }
      return { dom };
    },
  };
});

function mountEditor(container, initialCode, apiDocsJson, onChange, onRunShortcut) {
  if (editorView) {
    editorView.destroy();
    editorView = null;
  }
  try {
    buildDocsIndex(JSON.parse(apiDocsJson || "[]"));
  } catch {
    buildDocsIndex([]);
  }

  const runKeymap = keymap.of([
    {
      key: "Mod-Enter",
      run: () => {
        if (onRunShortcut) onRunShortcut();
        return true;
      },
    },
  ]);

  const state = EditorState.create({
    doc: initialCode || "",
    extensions: [
      basicSetup,
      rust(),
      oneDark,
      lintGutter(),
      autocompletion({
        override: [cadCompleter],
        activateOnTyping: true,
        maxRenderedOptions: 40,
      }),
      cadHoverTooltip,
      runKeymap,
      EditorView.updateListener.of((update) => {
        if (update.docChanged && !suppressChange && onChange) {
          onChange(update.state.doc.toString());
        }
      }),
    ],
  });

  editorView = new EditorView({ state, parent: container });
}

function setEditorCode(code) {
  if (!editorView) return;
  const current = editorView.state.doc.toString();
  if (current === code) return;
  suppressChange = true;
  editorView.dispatch({
    changes: { from: 0, to: current.length, insert: code },
  });
  suppressChange = false;
}

function setEditorDiagnostics(diagsJson) {
  if (!editorView) return;
  let diags = [];
  try {
    diags = JSON.parse(diagsJson || "[]");
  } catch {
    diags = [];
  }
  const doc = editorView.state.doc;
  const cmDiags = diags.map((d) => {
    const lineNum = Math.max(1, Math.min(d.line || 1, doc.lines));
    const lineObj = doc.line(lineNum);
    const colOffset = Math.max(0, Math.min((d.col || 1) - 1, lineObj.length));
    const from = lineObj.from + colOffset;
    const to = Math.min(lineObj.to, Math.max(from + 1, lineObj.to));
    return {
      from: Math.min(from, doc.length),
      to: Math.min(Math.max(to, from), doc.length),
      severity: d.severity || "error",
      message: d.message || "Error",
    };
  });
  editorView.dispatch(setDiagnostics(editorView.state, cmDiags));
}

function setLiveFaceNames(namesJson) {
  try {
    liveFaceNames = JSON.parse(namesJson || "[]");
  } catch {
    liveFaceNames = [];
  }
}

function insertAtCursor(text) {
  if (!editorView) return;
  const sel = editorView.state.selection.main;
  editorView.dispatch({
    changes: { from: sel.from, to: sel.to, insert: text },
    selection: { anchor: sel.from + text.length },
  });
  editorView.focus();
}

function jumpToLine(lineNum) {
  if (!editorView) return;
  const doc = editorView.state.doc;
  const clamped = Math.max(1, Math.min(lineNum || 1, doc.lines));
  const line = doc.line(clamped);
  editorView.dispatch({
    selection: { anchor: line.from },
    effects: EditorView.scrollIntoView(line.from, { y: "center" }),
  });
  editorView.focus();
}

// =========================================================================
// Three.js Z-Up CAD Viewport (Render-On-Demand — 0% idle CPU/GPU)
// =========================================================================

function mountViewport(container, onFaceHover, onFaceClick) {
  if (vpState) {
    vpState.dispose();
    vpState = null;
  }

  const scene = new THREE.Scene();

  const width = container.clientWidth || 640;
  const height = container.clientHeight || 480;

  const camera = new THREE.PerspectiveCamera(40, width / height, 0.1, 10000);
  camera.up.set(0, 0, 1); // CAD Z-up convention
  camera.position.set(95, -95, 75);

  const renderer = new THREE.WebGLRenderer({
    antialias: true,
    alpha: true,
    powerPreference: "high-performance",
  });
  renderer.localClippingEnabled = true;
  renderer.setPixelRatio(Math.min(window.devicePixelRatio || 1, 2));
  renderer.setSize(width, height);
  renderer.toneMapping = THREE.ACESFilmicToneMapping;
  renderer.toneMappingExposure = 1.05;
  container.innerHTML = "";
  container.appendChild(renderer.domElement);

  const controls = new OrbitControls(camera, renderer.domElement);
  controls.enableDamping = true;
  controls.dampingFactor = 0.1;
  controls.target.set(0, 0, 10);

  // Studio 3-point CAD lighting
  scene.add(new THREE.HemisphereLight(0xdce8ff, 0x2a3342, 0.85));

  const keyLight = new THREE.DirectionalLight(0xffffff, 1.15);
  keyLight.position.set(120, -90, 180);
  scene.add(keyLight);

  const fillLight = new THREE.DirectionalLight(0x9ec5ff, 0.55);
  fillLight.position.set(-140, 110, 80);
  scene.add(fillLight);

  const rimLight = new THREE.DirectionalLight(0xffe1c2, 0.35);
  rimLight.position.set(20, 160, -80);
  scene.add(rimLight);

  // XY engineering grid
  const grid = new THREE.GridHelper(200, 20, 0x3b4a64, 0x252f42);
  grid.rotation.x = Math.PI / 2;
  grid.position.z = -0.02;
  scene.add(grid);

  const axes = new THREE.AxesHelper(22);
  scene.add(axes);

  const modelGroup = new THREE.Group();
  scene.add(modelGroup);

  const highlightGroup = new THREE.Group();
  scene.add(highlightGroup);

  const edgeGroup = new THREE.Group();
  scene.add(edgeGroup);

  // Cross-section clipping plane + visual guide frame
  const clipPlane = new THREE.Plane(new THREE.Vector3(0, 0, -1), 0);
  let clipState = { enabled: false, axis: "z", t: 0.5, flip: false };

  const clipGuideGroup = new THREE.Group();
  clipGuideGroup.visible = false;
  const clipQuadGeo = new THREE.PlaneGeometry(1, 1);
  const clipQuadMat = new THREE.MeshBasicMaterial({
    color: 0x4e9af1,
    transparent: true,
    opacity: 0.08,
    side: THREE.DoubleSide,
    depthWrite: false,
  });
  const clipQuad = new THREE.Mesh(clipQuadGeo, clipQuadMat);
  const clipBorderGeo = new THREE.EdgesGeometry(clipQuadGeo);
  const clipBorderMat = new THREE.LineBasicMaterial({
    color: 0x60a5fa,
    transparent: true,
    opacity: 0.55,
  });
  const clipBorder = new THREE.LineSegments(clipBorderGeo, clipBorderMat);
  clipGuideGroup.add(clipQuad);
  clipGuideGroup.add(clipBorder);
  scene.add(clipGuideGroup);

  const highlightMat = new THREE.MeshStandardMaterial({
    color: 0x99ccff,
    emissive: 0x3b82f6,
    emissiveIntensity: 0.22,
    roughness: 0.32,
    metalness: 0.08,
    transparent: true,
    opacity: 0.55,
    polygonOffset: true,
    polygonOffsetFactor: -2.0,
    polygonOffsetUnits: -2.0,
    side: THREE.DoubleSide,
  });

  // Render-on-demand loop: only runs while camera is moving/damping or scene changes
  let rafId = 0;
  let isInteracting = false;
  let lastCamPos = new THREE.Vector3();
  let lastTarget = new THREE.Vector3();

  function renderFrame() {
    rafId = 0;
    lastCamPos.copy(camera.position);
    lastTarget.copy(controls.target);

    controls.update();
    renderer.render(scene, camera);

    const moved =
      camera.position.distanceToSquared(lastCamPos) > 1e-7 ||
      controls.target.distanceToSquared(lastTarget) > 1e-7;

    if (isInteracting || moved) {
      rafId = requestAnimationFrame(renderFrame);
    }
  }

  function requestRender() {
    if (!rafId) {
      rafId = requestAnimationFrame(renderFrame);
    }
  }

  controls.addEventListener("start", () => {
    isInteracting = true;
    requestRender();
  });
  controls.addEventListener("change", () => {
    requestRender();
  });
  controls.addEventListener("end", () => {
    isInteracting = false;
    requestRender(); // lets damping coast smoothly to a halt
  });

  // Throttled raycast hover picking (skipped while orbiting)
  const raycaster = new THREE.Raycaster();
  const pointer = new THREE.Vector2();
  let downPos = null;
  let lastHoverKey = "";
  let hoverRaf = 0;
  let pendingPointerEv = null;
  let opts = { showEdges: true, xray: false, wireframe: false, showGrid: true };
  let hasFramedOnce = false;
  let currentBounds = new THREE.Box3();

  function clearHighlight() {
    if (highlightGroup.children.length === 0) return;
    for (const obj of [...highlightGroup.children]) {
      obj.geometry.dispose();
      highlightGroup.remove(obj);
    }
    requestRender();
  }

  function addHighlightOverlay(srcMesh, triIndices) {
    if (!triIndices || triIndices.length === 0) return;
    const geo = new THREE.BufferGeometry();
    // Share vertex position/normal buffers directly (zero vertex copy)
    geo.setAttribute("position", srcMesh.geometry.getAttribute("position"));
    geo.setAttribute("normal", srcMesh.geometry.getAttribute("normal"));
    geo.setIndex(new THREE.BufferAttribute(triIndices, 1));
    highlightGroup.add(new THREE.Mesh(geo, highlightMat));
  }

  function highlightExactFace(srcMesh, labelIdx) {
    clearHighlight();
    if (!srcMesh || labelIdx == null) return;
    const map = srcMesh.userData.triIndicesByLabel;
    const indices = map ? map.get(labelIdx) : null;
    if (indices && indices.length > 0) {
      addHighlightOverlay(srcMesh, indices);
      requestRender();
    }
  }

  function highlightByFaceName(faceName) {
    clearHighlight();
    if (!faceName) return;
    const target = faceName.trim();
    let any = false;
    for (const mesh of modelGroup.children) {
      const ud = mesh.userData;
      if (!ud || !ud.faceLabels || !ud.triIndicesByLabel) continue;
      const matchedChunks = [];
      let totalLen = 0;
      for (let i = 0; i < ud.faceLabels.length; i++) {
        const names = ud.faceLabels[i].split(",").map((s) => s.trim());
        if (names.includes(target)) {
          const chunk = ud.triIndicesByLabel.get(i);
          if (chunk && chunk.length > 0) {
            matchedChunks.push(chunk);
            totalLen += chunk.length;
          }
        }
      }
      if (totalLen > 0) {
        const merged = new Uint32Array(totalLen);
        let off = 0;
        for (const c of matchedChunks) {
          merged.set(c, off);
          off += c.length;
        }
        addHighlightOverlay(mesh, merged);
        any = true;
      }
    }
    if (any) requestRender();
  }

  function pickFace(ev) {
    if (modelGroup.children.length === 0) return null;
    const rect = renderer.domElement.getBoundingClientRect();
    pointer.x = ((ev.clientX - rect.left) / rect.width) * 2 - 1;
    pointer.y = -((ev.clientY - rect.top) / rect.height) * 2 + 1;
    raycaster.setFromCamera(pointer, camera);
    const hits = raycaster.intersectObjects(modelGroup.children, false);
    if (hits.length === 0) return null;
    // Skip hits on the clipped-away side so users can pick internal cavity faces through a section cut!
    const hit = clipState.enabled
      ? hits.find((h) => clipPlane.distanceToPoint(h.point) >= -1e-4)
      : hits[0];
    if (!hit) return null;
    const ud = hit.object.userData;
    if (!ud || hit.faceIndex == null) return null;
    const labelIdx = ud.triFaceIdx[hit.faceIndex];
    const faceName = ud.faceLabels[labelIdx] || "";
    return { mesh: hit.object, labelIdx, partName: ud.partName, faceName };
  }

  const onPointerMove = (ev) => {
    if (isInteracting) return;
    pendingPointerEv = ev;
    if (!hoverRaf) {
      hoverRaf = requestAnimationFrame(() => {
        hoverRaf = 0;
        if (!pendingPointerEv || isInteracting) return;
        const hit = pickFace(pendingPointerEv);
        const key = hit ? `${hit.mesh.id}:${hit.labelIdx}` : "";
        if (key !== lastHoverKey) {
          lastHoverKey = key;
          const text = hit ? hit.faceName : "";
          renderer.domElement.style.cursor = text ? "pointer" : "grab";
          if (hit) {
            highlightExactFace(hit.mesh, hit.labelIdx);
          } else {
            clearHighlight();
          }
          if (onFaceHover) onFaceHover(text);
        }
      });
    }
  };

  const onPointerLeave = () => {
    pendingPointerEv = null;
    if (lastHoverKey !== "") {
      lastHoverKey = "";
      clearHighlight();
      if (onFaceHover) onFaceHover("");
    }
  };

  const onPointerDown = (ev) => {
    downPos = { x: ev.clientX, y: ev.clientY };
  };

  const onPointerUp = (ev) => {
    if (!downPos) return;
    const dx = ev.clientX - downPos.x;
    const dy = ev.clientY - downPos.y;
    downPos = null;
    if (Math.hypot(dx, dy) < 4) {
      const hit = pickFace(ev);
      if (hit && hit.faceName && onFaceClick) {
        const primary = hit.faceName.split(",")[0].trim();
        onFaceClick(primary);
      }
    }
  };

  renderer.domElement.addEventListener("pointermove", onPointerMove);
  renderer.domElement.addEventListener("pointerleave", onPointerLeave);
  renderer.domElement.addEventListener("pointerdown", onPointerDown);
  renderer.domElement.addEventListener("pointerup", onPointerUp);

  const resizeObserver = new ResizeObserver(() => {
    const w = container.clientWidth || 1;
    const h = container.clientHeight || 1;
    camera.aspect = w / h;
    camera.updateProjectionMatrix();
    renderer.setSize(w, h);
    requestRender();
  });
  resizeObserver.observe(container);

  function fitCamera(viewDir = null) {
    if (currentBounds.isEmpty()) return;
    const center = currentBounds.getCenter(new THREE.Vector3());
    const size = currentBounds.getSize(new THREE.Vector3());
    const maxDim = Math.max(size.x, size.y, size.z, 10);
    const dist = maxDim * 1.85;
    const dir = viewDir
      ? new THREE.Vector3(...viewDir).normalize()
      : new THREE.Vector3(1, -1.15, 0.85).normalize();
    camera.position.copy(center).addScaledVector(dir, dist);
    controls.target.copy(center);
    controls.update();
    requestRender();
  }

  function updateClipPlaneGeometry() {
    if (!clipState.enabled || currentBounds.isEmpty()) {
      clipGuideGroup.visible = false;
      return;
    }

    const min = currentBounds.min;
    const max = currentBounds.max;
    const size = currentBounds.getSize(new THREE.Vector3());
    const center = currentBounds.getCenter(new THREE.Vector3());
    const pad = Math.max(size.x, size.y, size.z, 10) * 0.04;
    const sign = clipState.flip ? 1 : -1;

    let pos = 0;
    if (clipState.axis === "x") {
      pos = THREE.MathUtils.lerp(min.x - pad, max.x + pad, clipState.t);
      clipPlane.set(new THREE.Vector3(sign, 0, 0), -sign * pos);
      clipGuideGroup.position.set(pos, center.y, center.z);
      clipGuideGroup.rotation.set(0, Math.PI / 2, 0);
      clipGuideGroup.scale.set(Math.max(size.z * 1.25, 16), Math.max(size.y * 1.25, 16), 1);
    } else if (clipState.axis === "y") {
      pos = THREE.MathUtils.lerp(min.y - pad, max.y + pad, clipState.t);
      clipPlane.set(new THREE.Vector3(0, sign, 0), -sign * pos);
      clipGuideGroup.position.set(center.x, pos, center.z);
      clipGuideGroup.rotation.set(Math.PI / 2, 0, 0);
      clipGuideGroup.scale.set(Math.max(size.x * 1.25, 16), Math.max(size.z * 1.25, 16), 1);
    } else {
      pos = THREE.MathUtils.lerp(min.z - pad, max.z + pad, clipState.t);
      clipPlane.set(new THREE.Vector3(0, 0, sign), -sign * pos);
      clipGuideGroup.position.set(center.x, center.y, pos);
      clipGuideGroup.rotation.set(0, 0, 0);
      clipGuideGroup.scale.set(Math.max(size.x * 1.25, 16), Math.max(size.y * 1.25, 16), 1);
    }
    clipGuideGroup.visible = true;
  }

  function applyOptions() {
    edgeGroup.visible = opts.showEdges;
    grid.visible = opts.showGrid;
    axes.visible = opts.showGrid;

    const planes = clipState.enabled ? [clipPlane] : [];
    highlightMat.clippingPlanes = planes;
    highlightMat.needsUpdate = true;

    for (const mesh of modelGroup.children) {
      if (mesh.material) {
        mesh.material.wireframe = opts.wireframe;
        mesh.material.transparent = opts.xray;
        mesh.material.opacity = opts.xray ? 0.42 : 1.0;
        mesh.material.depthWrite = !opts.xray;
        mesh.material.clippingPlanes = planes;
        mesh.material.side = clipState.enabled ? THREE.DoubleSide : THREE.FrontSide;
        mesh.material.needsUpdate = true;
      }
    }
    for (const line of edgeGroup.children) {
      if (line.material) {
        line.material.clippingPlanes = planes;
        line.material.needsUpdate = true;
      }
    }
    updateClipPlaneGeometry();
    requestRender();
  }

  function clearMeshes() {
    clearHighlight();
    lastHoverKey = "";
    for (const obj of [...modelGroup.children]) {
      obj.geometry.dispose();
      obj.material.dispose();
      modelGroup.remove(obj);
    }
    for (const obj of [...edgeGroup.children]) {
      obj.geometry.dispose();
      obj.material.dispose();
      edgeGroup.remove(obj);
    }
  }

  function updateParts(parts, shouldAutoFit) {
    clearMeshes();
    currentBounds = new THREE.Box3();

    for (const p of parts || []) {
      const geo = new THREE.BufferGeometry();
      // Zero-copy: p.positions / p.normals / p.indices are transferred TypedArrays from the Worker!
      const posArr = p.positions instanceof Float32Array ? p.positions : new Float32Array(p.positions);
      const nrmArr = p.normals instanceof Float32Array ? p.normals : new Float32Array(p.normals);
      const idxArr = p.indices instanceof Uint32Array ? p.indices : new Uint32Array(p.indices);

      geo.setAttribute("position", new THREE.BufferAttribute(posArr, 3));
      geo.setAttribute("normal", new THREE.BufferAttribute(nrmArr, 3));
      geo.setIndex(new THREE.BufferAttribute(idxArr, 1));
      geo.computeBoundingBox();

      const mat = new THREE.MeshStandardMaterial({
        color: new THREE.Color(p.color || "#5b9bd5"),
        roughness: 0.36,
        metalness: 0.14,
        polygonOffset: true,
        polygonOffsetFactor: 1.0,
        polygonOffsetUnits: 1.0,
      });

      // Pre-group triangle vertex indices by B-rep face labelIdx for O(1) hover highlighting
      const triFaceIdx = p.tri_face_idx || [];
      const counts = new Map();
      for (let t = 0; t < triFaceIdx.length; t++) {
        const lid = triFaceIdx[t];
        counts.set(lid, (counts.get(lid) || 0) + 3);
      }
      const triIndicesByLabel = new Map();
      const offsets = new Map();
      for (const [lid, cnt] of counts.entries()) {
        triIndicesByLabel.set(lid, new Uint32Array(cnt));
        offsets.set(lid, 0);
      }
      for (let t = 0; t < triFaceIdx.length; t++) {
        const lid = triFaceIdx[t];
        const dst = triIndicesByLabel.get(lid);
        const off = offsets.get(lid);
        const base = t * 3;
        dst[off] = idxArr[base];
        dst[off + 1] = idxArr[base + 1];
        dst[off + 2] = idxArr[base + 2];
        offsets.set(lid, off + 3);
      }

      const mesh = new THREE.Mesh(geo, mat);
      mesh.userData = {
        partName: p.name,
        faceLabels: p.face_labels || [],
        triFaceIdx,
        triIndicesByLabel,
      };
      modelGroup.add(mesh);

      if (geo.boundingBox) {
        currentBounds.union(geo.boundingBox);
      }

      if (p.edge_positions && p.edge_positions.length > 0) {
        const edgeArr =
          p.edge_positions instanceof Float32Array
            ? p.edge_positions
            : new Float32Array(p.edge_positions);
        const edgeGeo = new THREE.BufferGeometry();
        edgeGeo.setAttribute("position", new THREE.BufferAttribute(edgeArr, 3));
        const edgeMat = new THREE.LineBasicMaterial({
          color: 0x0b0f17,
          transparent: true,
          opacity: 0.78,
        });
        edgeGroup.add(new THREE.LineSegments(edgeGeo, edgeMat));
      }
    }

    applyOptions();

    if ((!hasFramedOnce || shouldAutoFit) && !currentBounds.isEmpty()) {
      fitCamera();
      hasFramedOnce = true;
    } else {
      requestRender();
    }
  }

  requestRender();

  vpState = {
    updateParts,
    highlightFaceName: highlightByFaceName,
    setClipPlane(enabled, axis, t, flip) {
      clipState = {
        enabled: !!enabled,
        axis: axis || "z",
        t: Number.isFinite(t) ? t : 0.5,
        flip: !!flip,
      };
      applyOptions();
    },
    setView(mode) {
      if (mode === "iso") fitCamera([1, -1.15, 0.85]);
      else if (mode === "top") fitCamera([0.001, -0.001, 1]);
      else if (mode === "front") fitCamera([0, -1, 0.001]);
      else if (mode === "right") fitCamera([1, 0, 0.001]);
      else if (mode === "fit") fitCamera();
    },
    setOptions(newOpts) {
      opts = { ...opts, ...newOpts };
      applyOptions();
    },
    dispose() {
      if (rafId) cancelAnimationFrame(rafId);
      if (hoverRaf) cancelAnimationFrame(hoverRaf);
      resizeObserver.disconnect();
      renderer.domElement.removeEventListener("pointermove", onPointerMove);
      renderer.domElement.removeEventListener("pointerleave", onPointerLeave);
      renderer.domElement.removeEventListener("pointerdown", onPointerDown);
      renderer.domElement.removeEventListener("pointerup", onPointerUp);
      clearMeshes();
      highlightMat.dispose();
      clipQuadGeo.dispose();
      clipQuadMat.dispose();
      clipBorderGeo.dispose();
      clipBorderMat.dispose();
      controls.dispose();
      renderer.dispose();
    },
  };
}

window.CodeCadBridge = {
  initWorker,
  requestEval,
  cancelEval,
  requestExportStep,
  requestExportStl,
  mountEditor,
  setEditorCode,
  setEditorDiagnostics,
  setLiveFaceNames,
  insertAtCursor,
  jumpToLine,
  mountViewport,
  highlightFaceName(name) {
    if (vpState) vpState.highlightFaceName(name || "");
  },
  setClipPlane(enabled, axis, t, flip) {
    if (vpState) vpState.setClipPlane(enabled, axis, t, flip);
  },
  setCameraView(mode) {
    if (vpState) vpState.setView(mode);
  },
  setViewportOptions(edges, xray, wireframe, grid) {
    if (vpState) {
      vpState.setOptions({
        showEdges: !!edges,
        xray: !!xray,
        wireframe: !!wireframe,
        showGrid: !!grid,
      });
    }
  },
};

window.dispatchEvent(new CustomEvent("codecad-bridge-ready"));

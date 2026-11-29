import { EditorState, Compartment } from "@codemirror/state";
import { EditorView, keymap, hoverTooltip } from "@codemirror/view";
import { basicSetup } from "codemirror";
import { rust } from "@codemirror/lang-rust";
import { oneDark } from "@codemirror/theme-one-dark";
import { autocompletion } from "@codemirror/autocomplete";
import { setDiagnostics, lintGutter } from "@codemirror/lint";

import * as THREE from "three";
import { OrbitControls } from "three/addons/controls/OrbitControls.js";

let editorView = null;
let apiDocs = [];
let apiDocsByName = new Map();
let liveFaceNames = [];
let suppressChange = false;

let vpState = null;

function buildDocsIndex(docs) {
  apiDocs = docs || [];
  apiDocsByName = new Map();
  for (const d of apiDocs) {
    if (!apiDocsByName.has(d.name)) {
      apiDocsByName.set(d.name, []);
    }
    apiDocsByName.get(d.name).push(d);
  }
}

function cadCompleter(context) {
  // 1. Inside double quotes -> autocomplete live springrep face names!
  const before = context.matchBefore(/"[a-zA-Z0-9_.\-]*$/);
  if (before && liveFaceNames.length > 0) {
    return {
      from: before.from + 1,
      options: liveFaceNames.map((name) => ({
        label: name,
        type: "property",
        detail: "face",
        info: "Live B-rep face name from current model",
      })),
    };
  }

  // 2. Method completion after `.`
  const afterDot = context.matchBefore(/\.[a-zA-Z_][a-zA-Z0-9_]*$/);
  if (afterDot) {
    return {
      from: afterDot.from + 1,
      options: apiDocs
        .filter((d) => d.kind === "method")
        .map((d) => ({
          label: d.name,
          type: "method",
          detail: d.signature,
          info: d.doc,
        })),
    };
  }

  // 3. Global functions + keywords
  const word = context.matchBefore(/[a-zA-Z_][a-zA-Z0-9_]*$/);
  if (!word || (word.from === word.to && !context.explicit)) return null;

  const keywords = ["let", "fn", "for", "in", "if", "else", "while", "return", "true", "false"];
  const opts = apiDocs.map((d) => ({
    label: d.name,
    type: d.kind === "method" ? "method" : "function",
    detail: d.signature,
    info: d.doc,
  }));
  for (const kw of keywords) {
    opts.push({ label: kw, type: "keyword" });
  }
  return { from: word.from, options: opts };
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
      autocompletion({ override: [cadCompleter] }),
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
// Three.js Z-Up CAD Viewport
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
  camera.up.set(0, 0, 1); // CAD Z-up convention!
  camera.position.set(95, -95, 75);

  const renderer = new THREE.WebGLRenderer({ antialias: true, alpha: true });
  renderer.setPixelRatio(Math.min(window.devicePixelRatio || 1, 2));
  renderer.setSize(width, height);
  renderer.toneMapping = THREE.ACESFilmicToneMapping;
  renderer.toneMappingExposure = 1.05;
  container.innerHTML = "";
  container.appendChild(renderer.domElement);

  const controls = new OrbitControls(camera, renderer.domElement);
  controls.enableDamping = true;
  controls.dampingFactor = 0.08;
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

  // XY engineering grid (rotate default XZ grid onto XY plane)
  const grid = new THREE.GridHelper(200, 20, 0x3b4a64, 0x252f42);
  grid.rotation.x = Math.PI / 2;
  grid.position.z = -0.02;
  scene.add(grid);

  const axes = new THREE.AxesHelper(22);
  scene.add(axes);

  const modelGroup = new THREE.Group();
  scene.add(modelGroup);

  const edgeGroup = new THREE.Group();
  scene.add(edgeGroup);

  const raycaster = new THREE.Raycaster();
  const pointer = new THREE.Vector2();
  let downPos = null;
  let lastHover = "";
  let opts = { showEdges: true, xray: false, wireframe: false, showGrid: true };
  let hasFramedOnce = false;
  let currentBounds = new THREE.Box3();

  function pickFace(ev) {
    const rect = renderer.domElement.getBoundingClientRect();
    pointer.x = ((ev.clientX - rect.left) / rect.width) * 2 - 1;
    pointer.y = -((ev.clientY - rect.top) / rect.height) * 2 + 1;
    raycaster.setFromCamera(pointer, camera);
    const hits = raycaster.intersectObjects(modelGroup.children, false);
    if (hits.length === 0) return null;
    const hit = hits[0];
    const ud = hit.object.userData;
    if (!ud || hit.faceIndex == null) return null;
    const labelIdx = ud.triFaceIdx[hit.faceIndex];
    const faceName = ud.faceLabels[labelIdx] || "";
    return { partName: ud.partName, faceName };
  }

  const onPointerMove = (ev) => {
    const hit = pickFace(ev);
    const text = hit ? hit.faceName : "";
    if (text !== lastHover) {
      lastHover = text;
      renderer.domElement.style.cursor = text ? "pointer" : "grab";
      if (onFaceHover) onFaceHover(text);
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
    // Treat as a click (not an orbit drag) if moved < 4px
    if (Math.hypot(dx, dy) < 4) {
      const hit = pickFace(ev);
      if (hit && hit.faceName && onFaceClick) {
        // If a face has multiple comma-separated names, insert the first primary tag
        const primary = hit.faceName.split(",")[0].trim();
        onFaceClick(primary);
      }
    }
  };

  renderer.domElement.addEventListener("pointermove", onPointerMove);
  renderer.domElement.addEventListener("pointerdown", onPointerDown);
  renderer.domElement.addEventListener("pointerup", onPointerUp);

  const resizeObserver = new ResizeObserver(() => {
    const w = container.clientWidth || 1;
    const h = container.clientHeight || 1;
    camera.aspect = w / h;
    camera.updateProjectionMatrix();
    renderer.setSize(w, h);
  });
  resizeObserver.observe(container);

  let rafId = 0;
  function animate() {
    rafId = requestAnimationFrame(animate);
    controls.update();
    renderer.render(scene, camera);
  }
  animate();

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
  }

  function applyOptions() {
    edgeGroup.visible = opts.showEdges;
    grid.visible = opts.showGrid;
    axes.visible = opts.showGrid;
    for (const mesh of modelGroup.children) {
      if (mesh.material) {
        mesh.material.wireframe = opts.wireframe;
        mesh.material.transparent = opts.xray;
        mesh.material.opacity = opts.xray ? 0.42 : 1.0;
        mesh.material.depthWrite = !opts.xray;
        mesh.material.needsUpdate = true;
      }
    }
  }

  function clearMeshes() {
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
      geo.setAttribute("position", new THREE.Float32BufferAttribute(p.positions, 3));
      geo.setAttribute("normal", new THREE.Float32BufferAttribute(p.normals, 3));
      geo.setIndex(p.indices);
      geo.computeBoundingBox();

      const mat = new THREE.MeshStandardMaterial({
        color: new THREE.Color(p.color || "#5b9bd5"),
        roughness: 0.36,
        metalness: 0.14,
        polygonOffset: true,
        polygonOffsetFactor: 1.0,
        polygonOffsetUnits: 1.0,
      });

      const mesh = new THREE.Mesh(geo, mat);
      mesh.userData = {
        partName: p.name,
        faceLabels: p.face_labels || [],
        triFaceIdx: p.tri_face_idx || [],
      };
      modelGroup.add(mesh);

      if (geo.boundingBox) {
        currentBounds.union(geo.boundingBox);
      }

      if (p.edge_positions && p.edge_positions.length > 0) {
        const edgeGeo = new THREE.BufferGeometry();
        edgeGeo.setAttribute(
          "position",
          new THREE.Float32BufferAttribute(p.edge_positions, 3)
        );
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
    }
  }

  vpState = {
    updateParts,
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
      cancelAnimationFrame(rafId);
      resizeObserver.disconnect();
      renderer.domElement.removeEventListener("pointermove", onPointerMove);
      renderer.domElement.removeEventListener("pointerdown", onPointerDown);
      renderer.domElement.removeEventListener("pointerup", onPointerUp);
      clearMeshes();
      controls.dispose();
      renderer.dispose();
    },
  };
}

window.CodeCadBridge = {
  mountEditor,
  setEditorCode,
  setEditorDiagnostics,
  setLiveFaceNames,
  insertAtCursor,
  jumpToLine,
  mountViewport,
  updateScene(parts, autoFit) {
    if (vpState) vpState.updateParts(parts, !!autoFit);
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

// Signal to Rust/WASM if it already booted before this module finished loading
window.dispatchEvent(new CustomEvent("codecad-bridge-ready"));

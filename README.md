# CodeCAD — Rhai + springrep + OpenCAMStudio

A browser-native, OpenSCAD-inspired parametric CAD & 3-axis CAM playground powered by **[springrep](https://github.com/springcraft-ai/springrep)** (exact safe-Rust B-rep kernel), **[OpenCAMStudio](https://github.com/pr0m1th3as/OpenCAMStudio)** (headless Rust 2.5D/3-axis CAM toolpath planner, heightfield simulator, and G-code post-processor), **`rhai`** (Rust-flavored embedded scripting), **Yew (WASM)**, **CodeMirror 6**, and **Three.js**.

![Screenshot](docs/screenshot.png)

Demo: https://nricciar.github.io/codecad/

## Running locally

```bash
cd crates/cad-web
trunk serve --open
```

Then open <http://127.0.0.1:8080>.

To run the native kernel/CAM test suite (validates all built-in CAD & CAM examples, collision/gouge verification, diagnostics, STEP export, and API metadata):

```bash
cargo test -p cad-core
```

## What's inside

- `crates/cad-core` — Pure-Rust CAD & CAM evaluation engine (`springrep` + `rhai` bindings, B-rep-to-CAM geometry extraction, central Tool Library, per-face smooth tessellation + exact B-rep edge sampling, STEP AP214 & STL exporters, and auto-generated API metadata from Rhai doc comments).
- `vendor/opencamstudio` — Vendored headless crates from [OpenCAMStudio](https://github.com/pr0m1th3as/OpenCAMStudio) (`cam-geo`, `cam-cldata`, `cam-model`, `cam-toolpath`, `cam-post`, `cam-sim`, GPL-3.0-only) compiled to WASM with minimal patches for target-mesh gouge verification and full outer stock clearing.
- `vendor/springrep` — Locally patched [springrep](https://github.com/springcraft-ai/springrep) `v2.1.1` (guards a debug-only `std::time::Instant::now()` call in `blend.rs` so fillets and chamfers work on `wasm32-unknown-unknown`).
- `crates/cad-web` — Yew 0.23 WASM frontend (with Web Worker off-thread evaluation) featuring:
  - **CodeMirror 6** editor with Rust/Rhai syntax highlighting, inline red error squiggles, hover documentation tooltips, and autocomplete (including **live `springrep` face names** inside quotes!).
  - **Three.js** Z-up CAD viewport with studio lighting, crisp B-rep edge curves, view presets (`Iso`, `Top`, `Front`, `Right`, `Fit`), `Edges` / `X-Ray` / `Wire` / `Grid` / `Section` toggles, and **hover/click face inspection** (click any 3D face to insert its `springrep` name at your editor cursor).
  - **Code-first CAM View & live 3D subtractive simulation** powered by OpenCAMStudio:
    - Multi-setup workflows (e.g., flipped parts and re-fixtured side ops) with a top-left setup switcher.
    - Central **Tool Library** modal (saved in `localStorage`) referenced from scripts via `tool(1)` / `tool("name")`.
    - Incremental heightfield material-removal playback (`1×`–`200×`, scrubber, animated cutter, color-coded backplot, rapid collision & target gouge verification).
    - Instant G-code re-posting and `.nc`/`.min` export for **Grbl**, **FluidNC**, **grblHAL**, **LinuxCNC**, **Fanuc**, **Haas**, and **Okuma**.
  - **Exact measurements HUD** (volume, surface area, bounding box, face/edge/triangle counts).
  - **Export STEP** (exact B-rep AP214, including colored multi-part assemblies) and **Export STL**.
  - **10 built-in examples**: Flanged Tube (Spool), Filleted Bracket, `[CAM]` Shell Enclosure (3-setup), Lofted Nozzle, Helical Spring & Pipe, Flanged Rotor Hub, Parametric Brick, `[CAM]` Pocketed Fixture Plate, `[CAM]` Adaptive Island Housing, and `[CAM]` NEMA-23 Motor Mount.

## Quick script cheat sheet

```rhai
// 2D profiles + extrude + booleans (+ union, - diff, & intersect) + named-edge fillet
let plate = rounded_rect(60, 40, 5).extrude(8, "plate");
let bore  = circle(16).extrude(xy().translate(0, 0, -1), 10, "bore");
let part  = (plate - bore).fillet(["plate.end", "bore.side"], 1.5, "round");
show_named(part, "plate", "#5b9bd5");

// Optional: attach a 3-axis CAM setup right in the same parametric script
let em6 = tool(1); // from the central Tool Library (or inline end_mill(6.0))
let job = cam_job(part, #{ name: "Top Op", stock_margin: 4.0, stock_top: 1.0, post: "grbl" });
job.face(em6, #{ stepdown: 1.0 })
   .pocket(em6, "bore.side", #{ stepdown: 2.5, plunge: "helix" })
   .profile(em6, "silhouette", #{ side: "outside", stepdown: 4.0 });
show_cam(job);
```

Use `show(part)` or `show_named(part, "name", "#4b8ec8")` to display multi-part colored assemblies, `show_cam(job)` (one or more times) to define CAM setups, or return a `Solid` (or `[Solid, ...]`) as the final expression. Press `Ctrl+Enter` / `Cmd+Enter` to run immediately, or toggle **API Reference** in the top bar to browse every available function and method.

## Credits & License

CodeCAD is licensed under **GPL-3.0** (see [LICENSE](LICENSE)) and builds on [springrep](https://github.com/springcraft-ai/springrep) and [OpenCAMStudio](https://github.com/pr0m1th3as/OpenCAMStudio).

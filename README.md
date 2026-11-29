# CodeCAD — Rhai + springrep Studio

A browser-native, OpenSCAD-inspired parametric CAD playground powered by **`springrep`** (exact safe-Rust B-rep kernel), **`rhai`** (Rust-flavored embedded scripting), **Yew (WASM)**, **CodeMirror 6**, and **Three.js**.

![Screenshot](docs/screenshot.png)

Demo: https://nricciar.github.io/codecad/

## Running locally

```bash
cd crates/cad-web
trunk serve --open
```

Then open <http://127.0.0.1:8080>.

To run the native kernel/script test suite (validates all built-in examples, diagnostics, STEP export, and API metadata):

```bash
cargo test -p cad-core
```

## What's inside

- `crates/cad-core` — Pure-Rust CAD evaluation engine (`springrep` + `rhai` bindings, per-face smooth tessellation + exact B-rep edge sampling, STEP AP214 & STL exporters, and auto-generated API metadata from Rhai doc comments).
- `vendor/springrep` — Locally patched `springrep v2.1.1` (guards a debug-only `std::time::Instant::now()` call in `blend.rs` so fillets and chamfers work on `wasm32-unknown-unknown`).
- `crates/cad-web` — Yew 0.23 WASM frontend with:
  - **CodeMirror 6** editor with Rust/Rhai syntax highlighting, inline red error squiggles, hover documentation tooltips, and autocomplete (including **live `springrep` face names** inside quotes!).
  - **Three.js** Z-up CAD viewport with studio lighting, crisp B-rep edge curves, view presets (`Iso`, `Top`, `Front`, `Right`, `Fit`), `Edges` / `X-Ray` / `Wire` / `Grid` toggles, and **hover/click face inspection** (click any 3D face to insert its `springrep` name at your editor cursor).
  - **Exact measurements HUD** (volume, surface area, bounding box, face/edge/triangle counts).
  - **Export STEP** (exact B-rep AP214, including colored multi-part assemblies) and **Export STL**.
  - **5 built-in examples**: Filleted Bracket, Shelled Enclosure, Lofted Nozzle, Helical Spring & Pipe, and Flanged Rotor Hub.

## Quick script cheat sheet

```rhai
// 2D profiles + extrude + booleans (+ union, - diff, & intersect) + named-edge fillet
let plate = rounded_rect(60, 40, 5).extrude(8, "plate");
let bore  = circle(16).extrude(xy().translate(0, 0, -1), 10, "bore");

(plate - bore)
    .fillet(["plate.end", "bore.side"], 1.5, "round")
```

Use `show(part)` or `show_named(part, "name", "#4b8ec8")` to display multi-part colored assemblies, or return a `Solid` (or `[Solid, ...]`) as the final expression. Press `Ctrl+Enter` / `Cmd+Enter` to run immediately, or toggle **API Reference** in the top bar to browse every available function and method.

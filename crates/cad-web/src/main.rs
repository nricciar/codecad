mod bridge;

use std::rc::Rc;

use cad_core::{ApiDocEntry, Diagnostic, ModelStats, api_docs, check_syntax, examples::EXAMPLES};
use gloo_timers::callback::Timeout;
use wasm_bindgen::{JsCast, closure::Closure};
use web_sys::{HtmlInputElement, HtmlSelectElement};
use yew::prelude::*;

#[derive(Clone, Copy, PartialEq, Eq)]
enum BottomTab {
    Problems,
    Faces,
    Console,
}

#[component]
fn App() -> Html {
    let docs: Rc<Vec<ApiDocEntry>> = use_memo((), |_| api_docs());
    let docs_json: Rc<String> = use_memo(docs.clone(), |d| {
        serde_json::to_string(d.as_ref()).unwrap_or_else(|_| "[]".into())
    });

    let bridge_ready = use_state(bridge::is_bridge_ready);
    let selected_example = use_state(|| EXAMPLES[0].id.to_string());
    let auto_run = use_state(|| true);
    let quality = use_state(|| 1.0f64);

    let is_building = use_state(|| true);
    let eval_ok = use_state(|| true);
    let eval_ms = use_state(|| 0.0f64);
    let diagnostics = use_state(Vec::<Diagnostic>::new);
    let logs = use_state(Vec::<String>::new);
    let face_names = use_state(Vec::<String>::new);
    let stats = use_state(ModelStats::default);

    let hovered_face = use_state(String::new);
    let active_tab = use_state(|| BottomTab::Problems);
    let show_docs = use_state(|| false);
    let docs_filter = use_state(String::new);

    let show_edges = use_state(|| true);
    let xray_mode = use_state(|| false);
    let wireframe_mode = use_state(|| false);
    let show_grid = use_state(|| true);

    let left_pct = use_state(|| 46.0f64);
    let dragging = use_state(|| false);

    let editor_ref = use_node_ref();
    let viewport_ref = use_node_ref();

    // Separate timers for fast syntax-lint (120ms) and background worker eval (500ms)
    let lint_timer = use_mut_ref(|| None::<Timeout>);
    let eval_timer = use_mut_ref(|| None::<Timeout>);
    let closures_hold = use_mut_ref(Vec::<Box<dyn std::any::Any>>::new);

    // CodeMirror owns the text buffer; keep latest copy in a RefCell so typing triggers ZERO Yew re-renders!
    let latest_code = use_mut_ref(|| EXAMPLES[0].code.to_string());
    let latest_quality = use_mut_ref(|| 1.0f64);
    let latest_auto_run = use_mut_ref(|| true);

    *latest_quality.borrow_mut() = *quality;
    *latest_auto_run.borrow_mut() = *auto_run;

    // Wait for `bridge.js` ES module if WASM booted first
    {
        let bridge_ready = bridge_ready.clone();
        use_effect_with((), move |_| {
            let mut listener_holder = None;
            if !*bridge_ready {
                if bridge::is_bridge_ready() {
                    bridge_ready.set(true);
                } else if let Some(win) = web_sys::window() {
                    let br = bridge_ready.clone();
                    let cb = Closure::<dyn FnMut()>::new(move || {
                        br.set(true);
                    });
                    let _ = win.add_event_listener_with_callback(
                        "codecad-bridge-ready",
                        cb.as_ref().unchecked_ref(),
                    );
                    listener_holder = Some((win, cb));
                }
            }
            move || {
                if let Some((win, cb)) = listener_holder {
                    let _ = win.remove_event_listener_with_callback(
                        "codecad-bridge-ready",
                        cb.as_ref().unchecked_ref(),
                    );
                }
            }
        });
    }

    // Mount CodeMirror + Three.js + Web Worker once bridge is ready
    {
        let editor_ref = editor_ref.clone();
        let viewport_ref = viewport_ref.clone();
        let docs_json = docs_json.clone();
        let latest_code = latest_code.clone();
        let latest_quality = latest_quality.clone();
        let latest_auto_run = latest_auto_run.clone();
        let lint_timer = lint_timer.clone();
        let eval_timer = eval_timer.clone();
        let hovered_face = hovered_face.clone();
        let closures_hold = closures_hold.clone();

        let is_building = is_building.clone();
        let eval_ok = eval_ok.clone();
        let eval_ms = eval_ms.clone();
        let diagnostics = diagnostics.clone();
        let logs = logs.clone();
        let face_names = face_names.clone();
        let stats = stats.clone();
        let active_tab = active_tab.clone();

        use_effect_with(*bridge_ready, move |ready| {
            if *ready
                && let (Some(ed_el), Some(vp_el)) = (editor_ref.cast(), viewport_ref.cast())
            {
                let initial = latest_code.borrow().clone();

                // 1. Worker callbacks (off-thread B-rep eval & STEP/STL export)
                let ib = is_building.clone();
                let on_busy = Closure::<dyn FnMut(bool)>::new(move |busy: bool| {
                    ib.set(busy);
                });

                let eo = eval_ok.clone();
                let em = eval_ms.clone();
                let dg = diagnostics.clone();
                let lg = logs.clone();
                let fnm = face_names.clone();
                let st = stats.clone();
                let at = active_tab.clone();
                let on_eval_done = Closure::<dyn FnMut(bool, f64, String, String, String, String)>::new(
                    move |ok: bool,
                          ms: f64,
                          diags_json: String,
                          logs_json: String,
                          faces_json: String,
                          stats_json: String| {
                        eo.set(ok);
                        em.set(ms);

                        let parsed_diags: Vec<Diagnostic> =
                            serde_json::from_str(&diags_json).unwrap_or_default();
                        let parsed_logs: Vec<String> =
                            serde_json::from_str(&logs_json).unwrap_or_default();

                        if ok {
                            if let Ok(parsed_faces) =
                                serde_json::from_str::<Vec<String>>(&faces_json)
                            {
                                fnm.set(parsed_faces);
                            }
                            if let Ok(parsed_stats) =
                                serde_json::from_str::<ModelStats>(&stats_json)
                            {
                                st.set(parsed_stats);
                            }
                        } else {
                            at.set(BottomTab::Problems);
                        }

                        dg.set(parsed_diags);
                        lg.set(parsed_logs);
                    },
                );

                let dg_exp = diagnostics.clone();
                let at_exp = active_tab.clone();
                let on_export_done = Closure::<dyn FnMut(bool, String, String, String, String)>::new(
                    move |ok: bool, filename: String, mime: String, content: String, error: String| {
                        if ok {
                            bridge::download_text_file(&filename, &content, &mime);
                        } else {
                            dg_exp.set(vec![Diagnostic {
                                line: 1,
                                col: 1,
                                severity: "error".into(),
                                message: error,
                            }]);
                            at_exp.set(BottomTab::Problems);
                        }
                    },
                );

                bridge::init_worker(&on_busy, &on_eval_done, &on_export_done);

                // 2. Editor on_change: ZERO Yew re-renders while typing!
                //    Fast 120ms syntax lint -> 500ms background Worker B-rep rebuild.
                let lc = latest_code.clone();
                let lq = latest_quality.clone();
                let lar = latest_auto_run.clone();
                let lt = lint_timer.clone();
                let et = eval_timer.clone();
                let dg_lint = diagnostics.clone();
                let eo_lint = eval_ok.clone();
                let on_change = Closure::<dyn FnMut(String)>::new(move |new_code: String| {
                    *lc.borrow_mut() = new_code.clone();

                    // Cancel any pending geometry rebuild while actively typing
                    *et.borrow_mut() = None;

                    // Fast syntax validation (~0.3 ms) directly into CodeMirror squiggles
                    let code_for_lint = new_code.clone();
                    let lq_for_eval = lq.clone();
                    let lar_for_eval = lar.clone();
                    let et_for_eval = et.clone();
                    let dg_for_lint = dg_lint.clone();
                    let eo_for_lint = eo_lint.clone();

                    let timer = Timeout::new(120, move || {
                        let syntax_diags = check_syntax(&code_for_lint);
                        let diags_json = serde_json::to_string(&syntax_diags)
                            .unwrap_or_else(|_| "[]".into());
                        bridge::set_editor_diagnostics(&diags_json);

                        if syntax_diags.is_empty() {
                            if *lar_for_eval.borrow() {
                                let q = *lq_for_eval.borrow();
                                let build_timer = Timeout::new(380, move || {
                                    bridge::request_eval(&code_for_lint, q, false);
                                });
                                *et_for_eval.borrow_mut() = Some(build_timer);
                            }
                        } else {
                            eo_for_lint.set(false);
                            dg_for_lint.set(syntax_diags);
                        }
                    });
                    *lt.borrow_mut() = Some(timer);
                });

                let lc2 = latest_code.clone();
                let lq2 = latest_quality.clone();
                let et2 = eval_timer.clone();
                let on_run_shortcut = Closure::<dyn FnMut()>::new(move || {
                    *et2.borrow_mut() = None;
                    let src = lc2.borrow().clone();
                    let q = *lq2.borrow();
                    bridge::request_eval(&src, q, false);
                });

                let hf = hovered_face.clone();
                let on_face_hover = Closure::<dyn FnMut(String)>::new(move |name: String| {
                    hf.set(name);
                });

                let on_face_click = Closure::<dyn FnMut(String)>::new(move |name: String| {
                    if !name.is_empty() {
                        bridge::insert_at_cursor(&format!("\"{name}\""));
                    }
                });

                bridge::mount_editor(&ed_el, &initial, &docs_json, &on_change, &on_run_shortcut);
                bridge::mount_viewport(&vp_el, &on_face_hover, &on_face_click);

                let mut holder = closures_hold.borrow_mut();
                holder.clear();
                holder.push(Box::new(on_busy));
                holder.push(Box::new(on_eval_done));
                holder.push(Box::new(on_export_done));
                holder.push(Box::new(on_change));
                holder.push(Box::new(on_run_shortcut));
                holder.push(Box::new(on_face_hover));
                holder.push(Box::new(on_face_click));

                // Kick off the initial example build in the background worker
                let q = *latest_quality.borrow();
                bridge::request_eval(&initial, q, true);
            }
            || ()
        });
    }

    // Sync viewport display options
    {
        use_effect_with(
            (*bridge_ready, *show_edges, *xray_mode, *wireframe_mode, *show_grid),
            |&(ready, edges, xray, wire, grid)| {
                if ready {
                    bridge::set_viewport_options(edges, xray, wire, grid);
                }
                || ()
            },
        );
    }

    let on_example_change = {
        let selected_example = selected_example.clone();
        let latest_code = latest_code.clone();
        let quality = quality.clone();
        let eval_timer = eval_timer.clone();
        let lint_timer = lint_timer.clone();
        Callback::from(move |e: Event| {
            if let Some(sel) = e.target_dyn_into::<HtmlSelectElement>() {
                let id = sel.value();
                if let Some(ex) = EXAMPLES.iter().find(|x| x.id == id) {
                    *lint_timer.borrow_mut() = None;
                    *eval_timer.borrow_mut() = None;
                    selected_example.set(id);
                    let src = ex.code.to_string();
                    *latest_code.borrow_mut() = src.clone();
                    bridge::set_editor_code(&src);
                    bridge::request_eval(&src, *quality, true);
                }
            }
        })
    };

    let on_quality_change = {
        let quality = quality.clone();
        let latest_code = latest_code.clone();
        Callback::from(move |e: Event| {
            if let Some(sel) = e.target_dyn_into::<HtmlSelectElement>()
                && let Ok(q) = sel.value().parse::<f64>()
            {
                quality.set(q);
                let src = latest_code.borrow().clone();
                bridge::request_eval(&src, q, false);
            }
        })
    };

    let on_run_click = {
        let latest_code = latest_code.clone();
        let quality = quality.clone();
        let eval_timer = eval_timer.clone();
        Callback::from(move |_| {
            *eval_timer.borrow_mut() = None;
            let src = latest_code.borrow().clone();
            bridge::request_eval(&src, *quality, false);
        })
    };

    let on_cancel_click = Callback::from(|_| {
        bridge::cancel_eval();
    });

    let on_export_step = {
        let latest_code = latest_code.clone();
        let selected_example = selected_example.clone();
        Callback::from(move |_| {
            let src = latest_code.borrow().clone();
            let fname = format!("{}.step", *selected_example);
            bridge::request_export_step(&src, &fname);
        })
    };

    let on_export_stl = {
        let latest_code = latest_code.clone();
        let quality = quality.clone();
        let selected_example = selected_example.clone();
        Callback::from(move |_| {
            let src = latest_code.borrow().clone();
            let fname = format!("{}.stl", *selected_example);
            bridge::request_export_stl(&src, *quality, &fname);
        })
    };

    let on_splitter_down = {
        let dragging = dragging.clone();
        Callback::from(move |e: MouseEvent| {
            e.prevent_default();
            dragging.set(true);
        })
    };

    let on_workspace_move = {
        let dragging = dragging.clone();
        let left_pct = left_pct.clone();
        Callback::from(move |e: MouseEvent| {
            if *dragging
                && let Some(win) = web_sys::window()
                && let Ok(w) = win.inner_width()
                && let Some(total) = w.as_f64()
                && total > 100.0
            {
                let pct = ((e.client_x() as f64) / total * 100.0).clamp(22.0, 76.0);
                left_pct.set(pct);
            }
        })
    };

    let on_workspace_up = {
        let dragging = dragging.clone();
        Callback::from(move |_| {
            if *dragging {
                dragging.set(false);
            }
        })
    };

    let filtered_docs: Vec<&ApiDocEntry> = {
        let q = docs_filter.to_lowercase();
        docs.iter()
            .filter(|d| {
                q.is_empty()
                    || d.name.to_lowercase().contains(&q)
                    || d.signature.to_lowercase().contains(&q)
                    || d.doc.to_lowercase().contains(&q)
            })
            .collect()
    };

    let sx = stats.bbox_max[0] - stats.bbox_min[0];
    let sy = stats.bbox_max[1] - stats.bbox_min[1];
    let sz = stats.bbox_max[2] - stats.bbox_min[2];

    html! {
        <div
            class="app-shell"
            onmousemove={on_workspace_move}
            onmouseup={on_workspace_up}
        >
            <header class="topbar">
                <div class="topbar-left">
                    <div class="brand">
                        <span class="brand-dot" />
                        <span>{"CodeCAD"}</span>
                        <span class="badge">{"springrep + rhai"}</span>
                    </div>

                    <select class="select" value={(*selected_example).clone()} onchange={on_example_change}>
                        { for EXAMPLES.iter().map(|ex| html! {
                            <option value={ex.id} selected={*selected_example == ex.id}>
                                {ex.title}
                            </option>
                        }) }
                    </select>

                    <button class="btn btn-primary" onclick={on_run_click} title="Run script (Ctrl/Cmd + Enter)">
                        {"▶ Run"}
                    </button>

                    <label class="toggle-label">
                        <input
                            type="checkbox"
                            checked={*auto_run}
                            onchange={{
                                let auto_run = auto_run.clone();
                                Callback::from(move |e: Event| {
                                    if let Some(inp) = e.target_dyn_into::<HtmlInputElement>() {
                                        auto_run.set(inp.checked());
                                    }
                                })
                            }}
                        />
                        {"Auto"}
                    </label>

                    <select class="select" value={quality.to_string()} onchange={on_quality_change} title="Mesh tessellation quality">
                        <option value="0.5" selected={(*quality - 0.5).abs() < 0.01}>{"Draft"}</option>
                        <option value="1" selected={(*quality - 1.0).abs() < 0.01}>{"Normal"}</option>
                        <option value="2" selected={(*quality - 2.0).abs() < 0.01}>{"High"}</option>
                    </select>
                </div>

                <div class="topbar-right">
                    { if *is_building {
                        html! {
                            <span class="status-pill busy">
                                <span class="spinner-dot" />
                                <span>{"Building…"}</span>
                                <button class="cancel-btn" onclick={on_cancel_click} title="Cancel current build">{"✕"}</button>
                            </span>
                        }
                    } else {
                        html! {
                            <span class={classes!("status-pill", if *eval_ok { "ok" } else { "err" })}>
                                { if *eval_ok {
                                    format!("✓ {:.0} ms", *eval_ms)
                                } else {
                                    format!("✕ {} error", diagnostics.len())
                                }}
                            </span>
                        }
                    }}

                    <button class="btn" onclick={on_export_step} title="Export exact B-rep STEP AP214">
                        {"⬇ STEP"}
                    </button>
                    <button class="btn" onclick={on_export_stl} title="Export triangle mesh STL">
                        {"⬇ STL"}
                    </button>
                    <button
                        class={classes!("btn", (*show_docs).then_some("btn-active"))}
                        onclick={{
                            let show_docs = show_docs.clone();
                            Callback::from(move |_| show_docs.set(!*show_docs))
                        }}
                    >
                        {"API Reference"}
                    </button>
                </div>
            </header>

            <main class="workspace">
                <section class="left-pane" style={format!("width: {:.2}%;", *left_pct)}>
                    <div class="editor-host" ref={editor_ref}>
                        { if !*bridge_ready {
                            html! { <div style="padding: 16px; color: #6e7d96;">{"Loading CodeMirror & Three.js…"}</div> }
                        } else { html! {} } }
                    </div>

                    <div class="bottom-panel">
                        <div class="bottom-tabs">
                            <button
                                class={classes!("tab-btn", (*active_tab == BottomTab::Problems).then_some("active"))}
                                onclick={{ let t = active_tab.clone(); Callback::from(move |_| t.set(BottomTab::Problems)) }}
                            >
                                {"Problems"}
                                <span class={classes!("tab-count", (!diagnostics.is_empty()).then_some("err"))}>
                                    {diagnostics.len()}
                                </span>
                            </button>
                            <button
                                class={classes!("tab-btn", (*active_tab == BottomTab::Faces).then_some("active"))}
                                onclick={{ let t = active_tab.clone(); Callback::from(move |_| t.set(BottomTab::Faces)) }}
                            >
                                {"Face Names"}
                                <span class="tab-count">{face_names.len()}</span>
                            </button>
                            <button
                                class={classes!("tab-btn", (*active_tab == BottomTab::Console).then_some("active"))}
                                onclick={{ let t = active_tab.clone(); Callback::from(move |_| t.set(BottomTab::Console)) }}
                            >
                                {"Console"}
                                <span class="tab-count">{logs.len()}</span>
                            </button>
                        </div>

                        <div class="bottom-body">
                            { match *active_tab {
                                BottomTab::Problems => {
                                    if diagnostics.is_empty() {
                                        html! { <div class="empty-hint">{"No errors — exact B-rep solid is valid."}</div> }
                                    } else {
                                        html! {
                                            <>
                                                { for diagnostics.iter().map(|d| {
                                                    let line = d.line;
                                                    html! {
                                                        <div
                                                            class="diag-item"
                                                            onclick={Callback::from(move |_| bridge::jump_to_line(line))}
                                                        >
                                                            <span class="diag-loc">{format!("L{}:{}", d.line, d.col)}</span>
                                                            <span>{&d.message}</span>
                                                        </div>
                                                    }
                                                }) }
                                            </>
                                        }
                                    }
                                }
                                BottomTab::Faces => {
                                    if face_names.is_empty() {
                                        html! { <div class="empty-hint">{"Run a script to inspect springrep face names."}</div> }
                                    } else {
                                        html! {
                                            <div class="face-chips">
                                                { for face_names.iter().map(|name| {
                                                    let n = name.clone();
                                                    html! {
                                                        <button
                                                            class="face-chip"
                                                            title="Click to insert into script"
                                                            onclick={Callback::from(move |_| bridge::insert_at_cursor(&format!("\"{n}\"")))}
                                                        >
                                                            {name}
                                                        </button>
                                                    }
                                                }) }
                                            </div>
                                        }
                                    }
                                }
                                BottomTab::Console => {
                                    if logs.is_empty() {
                                        html! { <div class="empty-hint">{"Use print(...) in your script to log values here."}</div> }
                                    } else {
                                        html! {
                                            <>
                                                { for logs.iter().map(|l| html! { <div class="log-line">{l}</div> }) }
                                            </>
                                        }
                                    }
                                }
                            }}
                        </div>
                    </div>
                </section>

                <div class="splitter" onmousedown={on_splitter_down} />

                <section class="right-pane">
                    <div class="viewport-host" ref={viewport_ref} />

                    <div class="viewport-toolbar">
                        <button class="vp-btn" onclick={Callback::from(|_| bridge::set_camera_view("iso"))}>{"Iso"}</button>
                        <button class="vp-btn" onclick={Callback::from(|_| bridge::set_camera_view("top"))}>{"Top"}</button>
                        <button class="vp-btn" onclick={Callback::from(|_| bridge::set_camera_view("front"))}>{"Front"}</button>
                        <button class="vp-btn" onclick={Callback::from(|_| bridge::set_camera_view("right"))}>{"Right"}</button>
                        <button class="vp-btn" onclick={Callback::from(|_| bridge::set_camera_view("fit"))}>{"Fit"}</button>
                        <button
                            class={classes!("vp-btn", (*show_edges).then_some("active"))}
                            onclick={{ let s = show_edges.clone(); Callback::from(move |_| s.set(!*s)) }}
                        >{"Edges"}</button>
                        <button
                            class={classes!("vp-btn", (*xray_mode).then_some("active"))}
                            onclick={{ let s = xray_mode.clone(); Callback::from(move |_| s.set(!*s)) }}
                        >{"X-Ray"}</button>
                        <button
                            class={classes!("vp-btn", (*wireframe_mode).then_some("active"))}
                            onclick={{ let s = wireframe_mode.clone(); Callback::from(move |_| s.set(!*s)) }}
                        >{"Wire"}</button>
                        <button
                            class={classes!("vp-btn", (*show_grid).then_some("active"))}
                            onclick={{ let s = show_grid.clone(); Callback::from(move |_| s.set(!*s)) }}
                        >{"Grid"}</button>
                    </div>

                    { if !hovered_face.is_empty() {
                        html! {
                            <div class="hud-face">
                                <span>{format!("face: {}", *hovered_face)}</span>
                                <span class="muted">{"click to insert"}</span>
                            </div>
                        }
                    } else {
                        html! {}
                    }}

                    <div class="hud-stats">
                        <div>{"Volume: "}<strong>{format!("{:.2} mm³", stats.total_volume)}</strong></div>
                        <div>{"Area:   "}<strong>{format!("{:.2} mm²", stats.total_area)}</strong></div>
                        <div>{"Size:   "}<strong>{format!("{sx:.1} × {sy:.1} × {sz:.1} mm")}</strong></div>
                        <div>{"B-rep:  "}<strong>{format!("{} faces · {} edges · {} tris", stats.total_faces, stats.total_edges, stats.total_triangles)}</strong></div>
                    </div>
                </section>

                { if *show_docs {
                    html! {
                        <aside class="docs-drawer">
                            <div class="docs-header">
                                <input
                                    class="docs-search"
                                    type="text"
                                    placeholder="Filter functions & methods (e.g. fillet, loft, shell)…"
                                    value={(*docs_filter).clone()}
                                    oninput={{
                                        let df = docs_filter.clone();
                                        Callback::from(move |e: InputEvent| {
                                            if let Some(inp) = e.target_dyn_into::<HtmlInputElement>() {
                                                df.set(inp.value());
                                            }
                                        })
                                    }}
                                />
                                <button
                                    class="btn"
                                    onclick={{ let sd = show_docs.clone(); Callback::from(move |_| sd.set(false)) }}
                                >{"✕"}</button>
                            </div>
                            <div class="docs-list">
                                { for filtered_docs.iter().map(|d| {
                                    let insert_name = d.name.clone();
                                    html! {
                                        <div
                                            class="doc-card"
                                            title="Click to insert into editor"
                                            onclick={Callback::from(move |_| bridge::insert_at_cursor(&insert_name))}
                                        >
                                            <div class="doc-sig">{&d.signature}</div>
                                            <div class="doc-text">{&d.doc}</div>
                                        </div>
                                    }
                                }) }
                            </div>
                        </aside>
                    }
                } else { html! {} } }
            </main>
        </div>
    }
}

fn main() {
    console_error_panic_hook::set_once();
    yew::Renderer::<App>::new().render();
}

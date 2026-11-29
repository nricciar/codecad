mod bridge;

use std::rc::Rc;

use cad_core::{
    ApiDocEntry, Diagnostic, ModelStats, api_docs, evaluate, examples::EXAMPLES, export_step,
    export_stl,
};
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
    let code = use_state(|| EXAMPLES[0].code.to_string());
    let auto_run = use_state(|| true);
    let quality = use_state(|| 1.0f64);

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
    let debounce_timer = use_mut_ref(|| None::<Timeout>);
    let closures_hold = use_mut_ref(Vec::<Box<dyn std::any::Any>>::new);
    let latest_code = use_mut_ref(|| EXAMPLES[0].code.to_string());
    let latest_quality = use_mut_ref(|| 1.0f64);
    let latest_auto_run = use_mut_ref(|| true);

    // Keep mutable refs synced for JS callbacks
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

    // Core evaluation trigger
    let run_eval = {
        let eval_ok = eval_ok.clone();
        let eval_ms = eval_ms.clone();
        let diagnostics = diagnostics.clone();
        let logs = logs.clone();
        let face_names = face_names.clone();
        let stats = stats.clone();
        let active_tab = active_tab.clone();
        Callback::from(move |(script, qual, auto_fit): (String, f64, bool)| {
            let t0 = bridge::now_ms();
            let res = evaluate(&script, qual);
            let elapsed = bridge::now_ms() - t0;

            eval_ms.set(elapsed);
            eval_ok.set(res.ok);

            let diags_json =
                serde_json::to_string(&res.diagnostics).unwrap_or_else(|_| "[]".into());
            bridge::set_editor_diagnostics(&diags_json);

            let faces_json =
                serde_json::to_string(&res.face_names).unwrap_or_else(|_| "[]".into());
            bridge::set_live_face_names(&faces_json);

            if res.ok {
                if let Ok(js_parts) = serde_wasm_bindgen::to_value(&res.parts) {
                    bridge::update_scene(js_parts, auto_fit);
                }
                stats.set(res.stats);
                face_names.set(res.face_names);
            } else {
                active_tab.set(BottomTab::Problems);
            }

            diagnostics.set(res.diagnostics);
            logs.set(res.logs);
        })
    };

    // Mount CodeMirror + Three.js once bridge is ready
    {
        let editor_ref = editor_ref.clone();
        let viewport_ref = viewport_ref.clone();
        let docs_json = docs_json.clone();
        let code = code.clone();
        let latest_code = latest_code.clone();
        let latest_quality = latest_quality.clone();
        let latest_auto_run = latest_auto_run.clone();
        let debounce_timer = debounce_timer.clone();
        let run_eval = run_eval.clone();
        let hovered_face = hovered_face.clone();
        let closures_hold = closures_hold.clone();

        use_effect_with(*bridge_ready, move |ready| {
            if *ready
                && let (Some(ed_el), Some(vp_el)) = (editor_ref.cast(), viewport_ref.cast())
            {
                let initial = latest_code.borrow().clone();

                let code_state = code.clone();
                let lc = latest_code.clone();
                let lq = latest_quality.clone();
                let lar = latest_auto_run.clone();
                let dt = debounce_timer.clone();
                let re = run_eval.clone();
                let on_change = Closure::<dyn FnMut(String)>::new(move |new_code: String| {
                    *lc.borrow_mut() = new_code.clone();
                    code_state.set(new_code.clone());
                    if *lar.borrow() {
                        let re2 = re.clone();
                        let q = *lq.borrow();
                        let timer = Timeout::new(350, move || {
                            re2.emit((new_code, q, false));
                        });
                        *dt.borrow_mut() = Some(timer);
                    }
                });

                let lc2 = latest_code.clone();
                let lq2 = latest_quality.clone();
                let re_shortcut = run_eval.clone();
                let on_run_shortcut = Closure::<dyn FnMut()>::new(move || {
                    let src = lc2.borrow().clone();
                    let q = *lq2.borrow();
                    re_shortcut.emit((src, q, false));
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
                holder.push(Box::new(on_change));
                holder.push(Box::new(on_run_shortcut));
                holder.push(Box::new(on_face_hover));
                holder.push(Box::new(on_face_click));

                // Run the initial example right away
                let q = *latest_quality.borrow();
                run_eval.emit((initial, q, true));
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
        let code = code.clone();
        let latest_code = latest_code.clone();
        let quality = quality.clone();
        let run_eval = run_eval.clone();
        Callback::from(move |e: Event| {
            if let Some(sel) = e.target_dyn_into::<HtmlSelectElement>() {
                let id = sel.value();
                if let Some(ex) = EXAMPLES.iter().find(|x| x.id == id) {
                    selected_example.set(id);
                    let src = ex.code.to_string();
                    *latest_code.borrow_mut() = src.clone();
                    code.set(src.clone());
                    bridge::set_editor_code(&src);
                    run_eval.emit((src, *quality, true));
                }
            }
        })
    };

    let on_quality_change = {
        let quality = quality.clone();
        let latest_code = latest_code.clone();
        let run_eval = run_eval.clone();
        Callback::from(move |e: Event| {
            if let Some(sel) = e.target_dyn_into::<HtmlSelectElement>()
                && let Ok(q) = sel.value().parse::<f64>()
            {
                quality.set(q);
                let src = latest_code.borrow().clone();
                run_eval.emit((src, q, false));
            }
        })
    };

    let on_run_click = {
        let latest_code = latest_code.clone();
        let quality = quality.clone();
        let run_eval = run_eval.clone();
        Callback::from(move |_| {
            let src = latest_code.borrow().clone();
            run_eval.emit((src, *quality, false));
        })
    };

    let on_export_step = {
        let latest_code = latest_code.clone();
        let selected_example = selected_example.clone();
        let diagnostics = diagnostics.clone();
        let active_tab = active_tab.clone();
        Callback::from(move |_| {
            let src = latest_code.borrow().clone();
            match export_step(&src) {
                Ok(step_txt) => {
                    let fname = format!("{}.step", *selected_example);
                    bridge::download_text_file(&fname, &step_txt, "application/step");
                }
                Err(msg) => {
                    diagnostics.set(vec![Diagnostic {
                        line: 1,
                        col: 1,
                        severity: "error".into(),
                        message: msg,
                    }]);
                    active_tab.set(BottomTab::Problems);
                }
            }
        })
    };

    let on_export_stl = {
        let latest_code = latest_code.clone();
        let quality = quality.clone();
        let selected_example = selected_example.clone();
        let diagnostics = diagnostics.clone();
        let active_tab = active_tab.clone();
        Callback::from(move |_| {
            let src = latest_code.borrow().clone();
            match export_stl(&src, *quality) {
                Ok(stl_txt) => {
                    let fname = format!("{}.stl", *selected_example);
                    bridge::download_text_file(&fname, &stl_txt, "model/stl");
                }
                Err(msg) => {
                    diagnostics.set(vec![Diagnostic {
                        line: 1,
                        col: 1,
                        severity: "error".into(),
                        message: msg,
                    }]);
                    active_tab.set(BottomTab::Problems);
                }
            }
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
                    <span class={classes!("status-pill", if *eval_ok { "ok" } else { "err" })}>
                        { if *eval_ok {
                            format!("✓ {:.0} ms", *eval_ms)
                        } else {
                            format!("✕ {} error", diagnostics.len())
                        }}
                    </span>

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

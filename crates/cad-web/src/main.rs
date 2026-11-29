mod bridge;

use std::rc::Rc;

use cad_core::{
    ApiDocEntry, Diagnostic, ModelStats, api_docs, check_syntax, examples::EXAMPLES, parse_params,
    update_param_in_script,
};
use gloo_timers::callback::{Interval, Timeout};
use wasm_bindgen::{JsCast, closure::Closure};
use web_sys::{HtmlInputElement, HtmlSelectElement};
use yew::prelude::*;

#[derive(Clone, Copy, PartialEq, Eq)]
enum BottomTab {
    Params,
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
    let show_vp_loader = use_state(|| false);
    let build_elapsed_ds = use_state(|| 0u32);
    let eval_ok = use_state(|| true);
    let eval_ms = use_state(|| 0.0f64);
    let diagnostics = use_state(Vec::<Diagnostic>::new);
    let logs = use_state(Vec::<String>::new);
    let face_names = use_state(Vec::<String>::new);
    let stats = use_state(ModelStats::default);
    let params = use_state(|| parse_params(EXAMPLES[0].code));

    let hovered_face = use_state(String::new);
    let active_tab = use_state(|| BottomTab::Params);
    let show_docs = use_state(|| false);
    let docs_filter = use_state(String::new);

    let show_edges = use_state(|| true);
    let xray_mode = use_state(|| false);
    let wireframe_mode = use_state(|| false);
    let show_grid = use_state(|| true);

    let clip_enabled = use_state(|| false);
    let clip_axis = use_state(|| "z".to_string());
    let clip_t = use_state(|| 0.5f64);
    let clip_flip = use_state(|| false);

    let left_pct = use_state(|| 46.0f64);
    let dragging = use_state(|| false);

    let editor_ref = use_node_ref();
    let viewport_ref = use_node_ref();

    // Separate timers for fast syntax-lint (120ms), background worker eval (500ms), and slider scrub (50ms)
    let lint_timer = use_mut_ref(|| None::<Timeout>);
    let eval_timer = use_mut_ref(|| None::<Timeout>);
    let param_timer = use_mut_ref(|| None::<Timeout>);
    let latest_params = use_mut_ref(|| parse_params(EXAMPLES[0].code));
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
        let params = params.clone();
        let latest_params = latest_params.clone();

        use_effect_with(*bridge_ready, move |ready| {
            if *ready && let (Some(ed_el), Some(vp_el)) = (editor_ref.cast(), viewport_ref.cast()) {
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
                let on_eval_done =
                    Closure::<dyn FnMut(bool, f64, String, String, String, String)>::new(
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
                let on_export_done =
                    Closure::<dyn FnMut(bool, String, String, String, String)>::new(
                        move |ok: bool,
                              filename: String,
                              mime: String,
                              content: String,
                              error: String| {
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
                let pr_lint = params.clone();
                let lp_lint = latest_params.clone();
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
                    let pr_for_lint = pr_lint.clone();
                    let lp_for_lint = lp_lint.clone();

                    let timer = Timeout::new(120, move || {
                        // Sync parameter sliders only if a parameter definition/value actually changed
                        let parsed_params = parse_params(&code_for_lint);
                        if *lp_for_lint.borrow() != parsed_params {
                            *lp_for_lint.borrow_mut() = parsed_params.clone();
                            pr_for_lint.set(parsed_params);
                        }

                        let syntax_diags = check_syntax(&code_for_lint);
                        let diags_json =
                            serde_json::to_string(&syntax_diags).unwrap_or_else(|_| "[]".into());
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

    // Show the viewport loading indicator only if a build takes >150ms (avoids flicker on fast edits)
    {
        let show_vp_loader = show_vp_loader.clone();
        let build_elapsed_ds = build_elapsed_ds.clone();
        use_effect_with(*is_building, move |building| {
            let mut delay_timer = None;
            let mut tick_interval = None;
            if *building {
                build_elapsed_ds.set(0);
                let svl = show_vp_loader.clone();
                delay_timer = Some(Timeout::new(150, move || {
                    svl.set(true);
                }));
                let ds = build_elapsed_ds.clone();
                let mut count = 0u32;
                tick_interval = Some(Interval::new(100, move || {
                    count += 1;
                    ds.set(count);
                }));
            } else {
                show_vp_loader.set(false);
                build_elapsed_ds.set(0);
            }
            move || {
                drop(delay_timer);
                drop(tick_interval);
            }
        });
    }

    // Sync viewport display options
    {
        use_effect_with(
            (
                *bridge_ready,
                *show_edges,
                *xray_mode,
                *wireframe_mode,
                *show_grid,
            ),
            |&(ready, edges, xray, wire, grid)| {
                if ready {
                    bridge::set_viewport_options(edges, xray, wire, grid);
                }
                || ()
            },
        );
    }

    // Sync 3D cross-section clip plane
    {
        use_effect_with(
            (
                *bridge_ready,
                *clip_enabled,
                (*clip_axis).clone(),
                *clip_t,
                *clip_flip,
            ),
            |(ready, enabled, axis, t, flip)| {
                if *ready {
                    bridge::set_clip_plane(*enabled, axis, *t, *flip);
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
        let param_timer = param_timer.clone();
        let params = params.clone();
        let latest_params = latest_params.clone();
        Callback::from(move |e: Event| {
            if let Some(sel) = e.target_dyn_into::<HtmlSelectElement>() {
                let id = sel.value();
                if let Some(ex) = EXAMPLES.iter().find(|x| x.id == id) {
                    *lint_timer.borrow_mut() = None;
                    *eval_timer.borrow_mut() = None;
                    *param_timer.borrow_mut() = None;
                    selected_example.set(id);
                    let src = ex.code.to_string();
                    let parsed = parse_params(&src);
                    *latest_params.borrow_mut() = parsed.clone();
                    params.set(parsed);
                    *latest_code.borrow_mut() = src.clone();
                    bridge::set_editor_code(&src);
                    bridge::request_eval(&src, *quality, true);
                }
            }
        })
    };

    let on_param_update = {
        let latest_code = latest_code.clone();
        let latest_quality = latest_quality.clone();
        let latest_params = latest_params.clone();
        let params = params.clone();
        let param_timer = param_timer.clone();
        let eval_timer = eval_timer.clone();
        Callback::from(move |(name, new_val, is_int): (String, f64, bool)| {
            if !new_val.is_finite() {
                return;
            }
            let updated = {
                let cur = latest_code.borrow();
                update_param_in_script(&cur, &name, new_val, is_int)
            };
            *latest_code.borrow_mut() = updated.clone();
            let parsed = parse_params(&updated);
            *latest_params.borrow_mut() = parsed.clone();
            params.set(parsed);
            bridge::set_editor_code(&updated);

            // Fast 50ms debounce while scrubbing sliders; Worker coalesces cleanly!
            *eval_timer.borrow_mut() = None;
            let q = *latest_quality.borrow();
            let timer = Timeout::new(50, move || {
                bridge::request_eval(&updated, q, false);
            });
            *param_timer.borrow_mut() = Some(timer);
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
                        <a
                            class="brand-link"
                            href="https://github.com/nricciar/codecad"
                            target="_blank"
                            rel="noopener noreferrer"
                            title="View CodeCAD on GitHub"
                        >
                            <span class="brand-dot" />
                            <span>{"CodeCAD"}</span>
                        </a>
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
                                <button class="cancel-btn" onclick={on_cancel_click.clone()} title="Cancel current build">{"✕"}</button>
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
                                class={classes!("tab-btn", (*active_tab == BottomTab::Params).then_some("active"))}
                                onclick={{ let t = active_tab.clone(); Callback::from(move |_| t.set(BottomTab::Params)) }}
                            >
                                {"Parameters"}
                                <span class="tab-count">{params.len()}</span>
                            </button>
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
                                BottomTab::Params => {
                                    if params.is_empty() {
                                        html! {
                                            <div class="empty-hint">
                                                {"Add a range comment to any "}
                                                <code>{"let"}</code>
                                                {" line to create a live slider, e.g. "}
                                                <code>{"let width = 60.0; // [20..120, 1] mm"}</code>
                                            </div>
                                        }
                                    } else {
                                        html! {
                                            <div class="params-grid">
                                                { for params.iter().map(|p| {
                                                    let name_slider = p.name.clone();
                                                    let name_num = p.name.clone();
                                                    let is_int = p.is_int;
                                                    let line = p.line;
                                                    let on_up_s = on_param_update.clone();
                                                    let on_up_n = on_param_update.clone();
                                                    let has_desc = !p.description.is_empty();
                                                    let tip = if has_desc {
                                                        format!("{} (click to jump to line {})", p.description, line)
                                                    } else {
                                                        format!("Jump to line {line}")
                                                    };
                                                    html! {
                                                        <div class="param-row">
                                                            <button
                                                                class={classes!("param-name", has_desc.then_some("has-tip"))}
                                                                title={tip}
                                                                onclick={Callback::from(move |_| bridge::jump_to_line(line))}
                                                            >
                                                                {&p.name}
                                                            </button>
                                                            <input
                                                                class="param-slider"
                                                                type="range"
                                                                min={p.min.to_string()}
                                                                max={p.max.to_string()}
                                                                step={p.step.to_string()}
                                                                value={p.value.to_string()}
                                                                oninput={Callback::from(move |e: InputEvent| {
                                                                    if let Some(inp) = e.target_dyn_into::<HtmlInputElement>()
                                                                        && let Ok(v) = inp.value().parse::<f64>()
                                                                    {
                                                                        on_up_s.emit((name_slider.clone(), v, is_int));
                                                                    }
                                                                })}
                                                            />
                                                            <input
                                                                class="param-num"
                                                                type="number"
                                                                step={p.step.to_string()}
                                                                value={cad_core::params::format_param_value(p.value, p.is_int)}
                                                                onchange={Callback::from(move |e: Event| {
                                                                    if let Some(inp) = e.target_dyn_into::<HtmlInputElement>()
                                                                        && let Ok(v) = inp.value().parse::<f64>()
                                                                    {
                                                                        on_up_n.emit((name_num.clone(), v, is_int));
                                                                    }
                                                                })}
                                                            />
                                                            <span class="param-unit">{&p.unit}</span>
                                                        </div>
                                                    }
                                                }) }
                                            </div>
                                        }
                                    }
                                }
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
                                                    let n_click = name.clone();
                                                    let n_enter = name.clone();
                                                    let is_active = hovered_face
                                                        .split(',')
                                                        .any(|part| part.trim() == name.as_str());
                                                    let hf_enter = hovered_face.clone();
                                                    let hf_leave = hovered_face.clone();
                                                    html! {
                                                        <button
                                                            class={classes!("face-chip", is_active.then_some("active"))}
                                                            title="Hover to highlight in 3D · Click to insert into script"
                                                            onmouseenter={Callback::from(move |_| {
                                                                bridge::highlight_face_name(&n_enter);
                                                                hf_enter.set(n_enter.clone());
                                                            })}
                                                            onmouseleave={Callback::from(move |_| {
                                                                bridge::highlight_face_name("");
                                                                hf_leave.set(String::new());
                                                            })}
                                                            onclick={Callback::from(move |_| bridge::insert_at_cursor(&format!("\"{n_click}\"")))}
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
                    <div
                        class={classes!("viewport-host", (*show_vp_loader).then_some("viewport-building"))}
                        ref={viewport_ref}
                    />

                    { if *show_vp_loader {
                        let secs = (*build_elapsed_ds as f64) / 10.0;
                        html! {
                            <>
                                <div class="vp-progress-track">
                                    <div class="vp-progress-bar" />
                                </div>
                                <div class="vp-loading-pill">
                                    <span class="vp-spinner" />
                                    <span>{"Building geometry…"}</span>
                                    <span class="vp-elapsed">{format!("{secs:.1}s")}</span>
                                    <button class="vp-cancel" onclick={on_cancel_click.clone()}>{"Cancel"}</button>
                                </div>
                            </>
                        }
                    } else {
                        html! {}
                    }}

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
                        <button
                            class={classes!("vp-btn", (*clip_enabled).then_some("active"))}
                            onclick={{ let c = clip_enabled.clone(); Callback::from(move |_| c.set(!*c)) }}
                            title="Slice model with an interactive X/Y/Z cross-section plane"
                        >{"Section"}</button>
                    </div>

                    { if *clip_enabled {
                        let axis_idx = match clip_axis.as_str() {
                            "x" => 0,
                            "y" => 1,
                            _ => 2,
                        };
                        let pad = sx.max(sy).max(sz).max(10.0) * 0.04;
                        let lo = stats.bbox_min[axis_idx] - pad;
                        let hi = stats.bbox_max[axis_idx] + pad;
                        let pos_mm = lo + (hi - lo) * (*clip_t);
                        let slider_val = ((*clip_t) * 1000.0).round() as i32;
                        html! {
                            <div class="section-bar">
                                <div class="axis-group">
                                    { for ["x", "y", "z"].into_iter().map(|ax| {
                                        let active = *clip_axis == ax;
                                        let ca = clip_axis.clone();
                                        html! {
                                            <button
                                                class={classes!("axis-btn", active.then_some("active"))}
                                                onclick={Callback::from(move |_| ca.set(ax.to_string()))}
                                            >
                                                {ax.to_uppercase()}
                                            </button>
                                        }
                                    }) }
                                </div>
                                <input
                                    class="section-slider"
                                    type="range"
                                    min="0"
                                    max="1000"
                                    value={slider_val.to_string()}
                                    oninput={{
                                        let ct = clip_t.clone();
                                        Callback::from(move |e: InputEvent| {
                                            if let Some(inp) = e.target_dyn_into::<HtmlInputElement>()
                                                && let Ok(v) = inp.value().parse::<f64>()
                                            {
                                                ct.set((v / 1000.0).clamp(0.0, 1.0));
                                            }
                                        })
                                    }}
                                />
                                <span class="section-readout">
                                    {format!("{} = {:.1} mm", clip_axis.to_uppercase(), pos_mm)}
                                </span>
                                <button
                                    class={classes!("axis-btn", (*clip_flip).then_some("active"))}
                                    title="Flip kept side of section cut"
                                    onclick={{ let cf = clip_flip.clone(); Callback::from(move |_| cf.set(!*cf)) }}
                                >{"⇄"}</button>
                            </div>
                        }
                    } else {
                        html! {}
                    }}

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

mod bridge;
mod storage;

use std::{cell::RefCell, rc::Rc};

use cad_core::{
    ApiDocEntry, Diagnostic, ModelStats, api_docs, check_syntax, disambiguate_names,
    examples::EXAMPLES, next_unique_name, parse_params, parse_script_name, sanitize_filename_stem,
    set_script_name, update_param_in_script,
};
use gloo_timers::callback::{Interval, Timeout};
use storage::{
    UserDoc, example_slot_id, is_user_slot, load_active_slot, load_user_docs, new_doc_id,
    save_active_slot, save_user_docs,
};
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

#[derive(Clone, Debug)]
enum PendingNav {
    LoadSlot(String, String),
    NewDoc,
    ImportFile(String, String),
}

#[derive(Clone, Debug)]
struct ImportConflict {
    existing_id: String,
    name: String,
    content: String,
}

fn resolve_initial_session() -> (Vec<UserDoc>, String, String) {
    let docs = load_user_docs();
    if let Some(saved_slot) = load_active_slot() {
        if let Some(d) = docs.iter().find(|x| x.id == saved_slot) {
            let code = d.code.clone();
            return (docs, saved_slot, code);
        }
        if let Some(ex_id) = saved_slot.strip_prefix("ex:")
            && let Some(ex) = EXAMPLES.iter().find(|x| x.id == ex_id)
        {
            return (docs, saved_slot, ex.code.to_string());
        }
    }
    let default_slot = example_slot_id(EXAMPLES[0].id);
    (docs, default_slot, EXAMPLES[0].code.to_string())
}

fn stem_from_filename(filename: &str) -> String {
    let base = filename.rsplit(['/', '\\']).next().unwrap_or(filename);
    let no_ext = base
        .strip_suffix(".rhai")
        .or_else(|| base.strip_suffix(".cad"))
        .or_else(|| base.strip_suffix(".txt"))
        .unwrap_or(base);
    let pretty = no_ext.replace(['_', '-'], " ").trim().to_string();
    if pretty.is_empty() {
        "Imported Script".into()
    } else {
        pretty
    }
}

fn export_stem_for_slot(slot_id: &str, code: &str) -> String {
    if let Some(name) = parse_script_name(code) {
        return sanitize_filename_stem(Some(&name));
    }
    if let Some(ex_id) = slot_id.strip_prefix("ex:") {
        return sanitize_filename_stem(Some(ex_id));
    }
    "untitled".into()
}

/// Update the active slot's code. If currently on a built-in Example, automatically forks
/// into a new user slot ("Untitled" unless the script has a `// @name:` header).
/// Returns `true` if the dropdown list or active slot changed.
fn upsert_active_doc(
    latest_slot: &Rc<RefCell<String>>,
    latest_docs: &Rc<RefCell<Vec<UserDoc>>>,
    new_code: &str,
) -> (bool, Vec<UserDoc>, String) {
    let cur_slot = latest_slot.borrow().clone();
    let now = js_sys::Date::now();

    if is_user_slot(&cur_slot) {
        let mut docs = latest_docs.borrow_mut();
        if let Some(doc) = docs.iter_mut().find(|d| d.id == cur_slot) {
            let old_name = doc.display_name();
            doc.code = new_code.to_string();
            doc.updated_at = now;
            let new_name = doc.display_name();
            let changed_meta = old_name != new_name;
            return (changed_meta, docs.clone(), cur_slot);
        }
    }

    // Fork from a built-in example (or missing slot) into a fresh user slot
    let new_id = new_doc_id();
    let mut docs = latest_docs.borrow_mut();
    docs.insert(
        0,
        UserDoc {
            id: new_id.clone(),
            code: new_code.to_string(),
            updated_at: now,
        },
    );
    *latest_slot.borrow_mut() = new_id.clone();
    (true, docs.clone(), new_id)
}

#[component]
fn App() -> Html {
    let docs_api: Rc<Vec<ApiDocEntry>> = use_memo((), |_| api_docs());
    let docs_json: Rc<String> = use_memo(docs_api.clone(), |d| {
        serde_json::to_string(d.as_ref()).unwrap_or_else(|_| "[]".into())
    });

    let initial_session = use_memo((), |_| resolve_initial_session());
    let (init_docs, init_slot, init_code) = (*initial_session).clone();

    let bridge_ready = use_state(bridge::is_bridge_ready);
    let user_docs = use_state(|| init_docs.clone());
    let active_slot = use_state(|| init_slot.clone());
    let auto_run = use_state(|| true);
    let quality = use_state(|| 1.0f64);

    let is_building = use_state(|| !init_code.trim().is_empty());
    let show_vp_loader = use_state(|| false);
    let build_elapsed_ds = use_state(|| 0u32);
    let eval_ok = use_state(|| true);
    let eval_ms = use_state(|| 0.0f64);
    let diagnostics = use_state(Vec::<Diagnostic>::new);
    let logs = use_state(Vec::<String>::new);
    let face_names = use_state(Vec::<String>::new);
    let stats = use_state(ModelStats::default);
    let params = use_state(|| parse_params(&init_code));

    let hovered_face = use_state(String::new);
    let active_tab = use_state(|| BottomTab::Params);
    let show_docs = use_state(|| false);
    let docs_filter = use_state(String::new);

    let show_save_modal = use_state(|| false);
    let save_name_input = use_state(String::new);

    let pending_untitled_nav = use_state(|| None::<PendingNav>);
    let untitled_name_input = use_state(String::new);
    let import_conflict = use_state(|| None::<ImportConflict>);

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

    // Timers: fast syntax lint (120ms), worker eval (500ms), slider scrub (50ms), autosave (400ms)
    let lint_timer = use_mut_ref(|| None::<Timeout>);
    let eval_timer = use_mut_ref(|| None::<Timeout>);
    let param_timer = use_mut_ref(|| None::<Timeout>);
    let autosave_timer = use_mut_ref(|| None::<Timeout>);
    let latest_params = use_mut_ref(|| parse_params(&init_code));
    let closures_hold = use_mut_ref(Vec::<Box<dyn std::any::Any>>::new);

    // CodeMirror owns the text buffer; keep refs synced so typing triggers ZERO unnecessary Yew re-renders!
    let latest_code = use_mut_ref(|| init_code.clone());
    let latest_slot = use_mut_ref(|| init_slot.clone());
    let latest_docs = use_mut_ref(|| init_docs.clone());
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

    // Helper callback to open the Save dialog pre-filled with the current `@name`
    let open_save_dialog = {
        let latest_code = latest_code.clone();
        let save_name_input = save_name_input.clone();
        let show_save_modal = show_save_modal.clone();
        Callback::from(move |_: ()| {
            let cur = latest_code.borrow().clone();
            save_name_input.set(parse_script_name(&cur).unwrap_or_default());
            show_save_modal.set(true);
        })
    };

    // Mount CodeMirror + Three.js + Web Worker once bridge is ready
    {
        let editor_ref = editor_ref.clone();
        let viewport_ref = viewport_ref.clone();
        let docs_json = docs_json.clone();
        let latest_code = latest_code.clone();
        let latest_slot = latest_slot.clone();
        let latest_docs = latest_docs.clone();
        let latest_quality = latest_quality.clone();
        let latest_auto_run = latest_auto_run.clone();
        let lint_timer = lint_timer.clone();
        let eval_timer = eval_timer.clone();
        let autosave_timer = autosave_timer.clone();
        let hovered_face = hovered_face.clone();
        let closures_hold = closures_hold.clone();

        let user_docs = user_docs.clone();
        let active_slot = active_slot.clone();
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
        let open_save_dialog = open_save_dialog.clone();

        use_effect_with(*bridge_ready, move |ready| {
            if *ready && let (Some(ed_el), Some(vp_el)) = (editor_ref.cast(), viewport_ref.cast()) {
                let initial = latest_code.borrow().clone();

                // 1. Worker callbacks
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

                // 2. Editor on_change:
                //    - Forks built-in Example into a new "Untitled" user slot on first edit
                //    - Autosaves user slot to localStorage (400ms debounce)
                //    - Updates dropdown title live when `// @name:` is edited/removed
                //    - Fast 120ms syntax lint -> 500ms background Worker B-rep rebuild
                let lc = latest_code.clone();
                let ls = latest_slot.clone();
                let ld = latest_docs.clone();
                let ud_state = user_docs.clone();
                let as_state = active_slot.clone();
                let lq = latest_quality.clone();
                let lar = latest_auto_run.clone();
                let lt = lint_timer.clone();
                let et = eval_timer.clone();
                let ast = autosave_timer.clone();
                let dg_lint = diagnostics.clone();
                let eo_lint = eval_ok.clone();
                let pr_lint = params.clone();
                let lp_lint = latest_params.clone();

                let on_change = Closure::<dyn FnMut(String)>::new(move |new_code: String| {
                    *lc.borrow_mut() = new_code.clone();

                    // Fork from Example -> new Untitled user slot, or update existing user slot in memory
                    let was_example = !is_user_slot(&ls.borrow());
                    let (meta_changed, docs_snap, slot_snap) =
                        upsert_active_doc(&ls, &ld, &new_code);

                    if meta_changed || was_example {
                        save_user_docs(&docs_snap);
                        save_active_slot(&slot_snap);
                        ud_state.set(docs_snap);
                        as_state.set(slot_snap);
                    } else {
                        // Debounced autosave to localStorage without triggering Yew re-renders
                        let ld_save = ld.clone();
                        let save_t = Timeout::new(400, move || {
                            save_user_docs(&ld_save.borrow());
                        });
                        *ast.borrow_mut() = Some(save_t);
                    }

                    // Cancel any pending geometry rebuild while actively typing
                    *et.borrow_mut() = None;

                    let code_for_lint = new_code.clone();
                    let lq_for_eval = lq.clone();
                    let lar_for_eval = lar.clone();
                    let et_for_eval = et.clone();
                    let dg_for_lint = dg_lint.clone();
                    let eo_for_lint = eo_lint.clone();
                    let pr_for_lint = pr_lint.clone();
                    let lp_for_lint = lp_lint.clone();

                    let timer = Timeout::new(120, move || {
                        let parsed_params = parse_params(&code_for_lint);
                        if *lp_for_lint.borrow() != parsed_params {
                            *lp_for_lint.borrow_mut() = parsed_params.clone();
                            pr_for_lint.set(parsed_params);
                        }

                        if code_for_lint.trim().is_empty() {
                            bridge::set_editor_diagnostics("[]");
                            bridge::clear_scene();
                            eo_for_lint.set(true);
                            dg_for_lint.set(Vec::new());
                            return;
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
                    if src.trim().is_empty() {
                        bridge::clear_scene();
                    } else {
                        bridge::request_eval(&src, q, false);
                    }
                });

                let osd = open_save_dialog.clone();
                let on_save_shortcut = Closure::<dyn FnMut()>::new(move || {
                    osd.emit(());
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

                bridge::mount_editor(
                    &ed_el,
                    &initial,
                    &docs_json,
                    &on_change,
                    &on_run_shortcut,
                    &on_save_shortcut,
                );
                bridge::mount_viewport(&vp_el, &on_face_hover, &on_face_click);

                let mut holder = closures_hold.borrow_mut();
                holder.clear();
                holder.push(Box::new(on_busy));
                holder.push(Box::new(on_eval_done));
                holder.push(Box::new(on_export_done));
                holder.push(Box::new(on_change));
                holder.push(Box::new(on_run_shortcut));
                holder.push(Box::new(on_save_shortcut));
                holder.push(Box::new(on_face_hover));
                holder.push(Box::new(on_face_click));

                if !initial.trim().is_empty() {
                    let q = *latest_quality.borrow();
                    bridge::request_eval(&initial, q, true);
                } else {
                    is_building.set(false);
                }
            }
            || ()
        });
    }

    // Show viewport loading indicator only if a build takes >150ms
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

    // Load any slot (user doc or built-in example) into the editor + viewport
    let load_slot = {
        let active_slot = active_slot.clone();
        let latest_slot = latest_slot.clone();
        let latest_code = latest_code.clone();
        let latest_docs = latest_docs.clone();
        let latest_quality = latest_quality.clone();
        let latest_params = latest_params.clone();
        let params = params.clone();
        let diagnostics = diagnostics.clone();
        let logs = logs.clone();
        let face_names = face_names.clone();
        let stats = stats.clone();
        let hovered_face = hovered_face.clone();
        let eval_ok = eval_ok.clone();
        let is_building = is_building.clone();
        let lint_timer = lint_timer.clone();
        let eval_timer = eval_timer.clone();
        let param_timer = param_timer.clone();
        let autosave_timer = autosave_timer.clone();

        Callback::from(move |(slot_id, src): (String, String)| {
            // Flush any pending autosave before switching
            *lint_timer.borrow_mut() = None;
            *eval_timer.borrow_mut() = None;
            *param_timer.borrow_mut() = None;
            *autosave_timer.borrow_mut() = None;
            save_user_docs(&latest_docs.borrow());
            save_active_slot(&slot_id);

            *latest_slot.borrow_mut() = slot_id.clone();
            *latest_code.borrow_mut() = src.clone();
            active_slot.set(slot_id);

            let parsed = parse_params(&src);
            *latest_params.borrow_mut() = parsed.clone();
            params.set(parsed);

            bridge::set_editor_code(&src);
            bridge::set_editor_diagnostics("[]");

            if src.trim().is_empty() {
                bridge::cancel_eval();
                bridge::clear_scene();
                is_building.set(false);
                eval_ok.set(true);
                diagnostics.set(Vec::new());
                logs.set(Vec::new());
                face_names.set(Vec::new());
                stats.set(ModelStats::default());
                hovered_face.set(String::new());
            } else {
                let q = *latest_quality.borrow();
                bridge::request_eval(&src, q, true);
            }
        })
    };

    // Execute a navigation action once any unsaved-untitled prompt has been resolved.
    let execute_nav = {
        let latest_docs = latest_docs.clone();
        let user_docs = user_docs.clone();
        let load_slot = load_slot.clone();
        let import_conflict = import_conflict.clone();
        Callback::from(move |nav: PendingNav| match nav {
            PendingNav::LoadSlot(slot_id, src) => {
                load_slot.emit((slot_id, src));
            }
            PendingNav::NewDoc => {
                let id = new_doc_id();
                let new_doc = UserDoc {
                    id: id.clone(),
                    code: String::new(),
                    updated_at: js_sys::Date::now(),
                };
                let snap = {
                    let mut docs = latest_docs.borrow_mut();
                    docs.insert(0, new_doc);
                    docs.clone()
                };
                save_user_docs(&snap);
                user_docs.set(snap);
                load_slot.emit((id, String::new()));
                bridge::focus_editor();
            }
            PendingNav::ImportFile(filename, content) => {
                let target_name =
                    parse_script_name(&content).unwrap_or_else(|| stem_from_filename(&filename));
                let final_code = if parse_script_name(&content).is_some() {
                    content
                } else {
                    set_script_name(&content, &target_name)
                };

                // Check if an existing saved user script already has this name (case-insensitive)
                let conflict_id = {
                    latest_docs
                        .borrow()
                        .iter()
                        .find(|d| d.display_name().eq_ignore_ascii_case(&target_name))
                        .map(|d| d.id.clone())
                };

                if let Some(existing_id) = conflict_id {
                    import_conflict.set(Some(ImportConflict {
                        existing_id,
                        name: target_name,
                        content: final_code,
                    }));
                } else {
                    let id = new_doc_id();
                    let snap = {
                        let mut docs = latest_docs.borrow_mut();
                        docs.insert(
                            0,
                            UserDoc {
                                id: id.clone(),
                                code: final_code.clone(),
                                updated_at: js_sys::Date::now(),
                            },
                        );
                        docs.clone()
                    };
                    save_user_docs(&snap);
                    user_docs.set(snap);
                    load_slot.emit((id, final_code));
                }
            }
        })
    };

    // Guard leaving an unnamed ("Untitled") user script:
    // - If completely empty, silently discard the empty slot and proceed.
    // - If non-empty, prompt the user to name/keep or discard before switching.
    let guard_untitled_then_nav = {
        let latest_slot = latest_slot.clone();
        let latest_code = latest_code.clone();
        let latest_docs = latest_docs.clone();
        let user_docs = user_docs.clone();
        let pending_untitled_nav = pending_untitled_nav.clone();
        let untitled_name_input = untitled_name_input.clone();
        let execute_nav = execute_nav.clone();
        Callback::from(move |nav: PendingNav| {
            let cur_slot = latest_slot.borrow().clone();
            let cur_code = latest_code.borrow().clone();

            if is_user_slot(&cur_slot) && parse_script_name(&cur_code).is_none() {
                if cur_code.trim().is_empty() {
                    // Already on an empty Untitled doc and clicking "+ New": just focus editor
                    if matches!(nav, PendingNav::NewDoc) {
                        bridge::focus_editor();
                        return;
                    }
                    // Silently clean up empty Untitled slot when switching away
                    let snap = {
                        let mut docs = latest_docs.borrow_mut();
                        docs.retain(|d| d.id != cur_slot);
                        docs.clone()
                    };
                    save_user_docs(&snap);
                    user_docs.set(snap);
                    execute_nav.emit(nav);
                } else {
                    untitled_name_input.set(String::new());
                    pending_untitled_nav.set(Some(nav));
                }
            } else {
                execute_nav.emit(nav);
            }
        })
    };

    let on_slot_change = {
        let latest_slot = latest_slot.clone();
        let latest_docs = latest_docs.clone();
        let guard = guard_untitled_then_nav.clone();
        Callback::from(move |e: Event| {
            if let Some(sel) = e.target_dyn_into::<HtmlSelectElement>() {
                let slot_id = sel.value();
                let cur_slot = latest_slot.borrow().clone();
                if slot_id == cur_slot {
                    return;
                }
                // Snap select back to current slot until guard confirms/executes the switch
                sel.set_value(&cur_slot);
                if let Some(doc) = latest_docs
                    .borrow()
                    .iter()
                    .find(|d| d.id == slot_id)
                    .cloned()
                {
                    guard.emit(PendingNav::LoadSlot(slot_id, doc.code));
                } else if let Some(ex_id) = slot_id.strip_prefix("ex:")
                    && let Some(ex) = EXAMPLES.iter().find(|x| x.id == ex_id)
                {
                    guard.emit(PendingNav::LoadSlot(slot_id, ex.code.to_string()));
                }
            }
        })
    };

    let on_new_click = {
        let guard = guard_untitled_then_nav.clone();
        Callback::from(move |_| {
            guard.emit(PendingNav::NewDoc);
        })
    };

    let on_import_click = {
        let guard = guard_untitled_then_nav.clone();
        let closures_hold = closures_hold.clone();
        Callback::from(move |_| {
            let g = guard.clone();
            let cb = Closure::<dyn FnMut(String, String)>::new(
                move |filename: String, content: String| {
                    g.emit(PendingNav::ImportFile(filename, content));
                },
            );
            bridge::open_text_file(&cb);
            closures_hold.borrow_mut().push(Box::new(cb));
        })
    };

    // Unsaved Untitled prompt actions
    let on_untitled_save_continue = {
        let latest_code = latest_code.clone();
        let latest_slot = latest_slot.clone();
        let latest_docs = latest_docs.clone();
        let user_docs = user_docs.clone();
        let untitled_name_input = untitled_name_input.clone();
        let pending_untitled_nav = pending_untitled_nav.clone();
        let execute_nav = execute_nav.clone();
        Callback::from(move |e: SubmitEvent| {
            e.prevent_default();
            let desired = (*untitled_name_input).trim().to_string();
            if !desired.is_empty() {
                let updated = {
                    let cur = latest_code.borrow();
                    set_script_name(&cur, &desired)
                };
                *latest_code.borrow_mut() = updated.clone();
                let (_, docs_snap, _) = upsert_active_doc(&latest_slot, &latest_docs, &updated);
                save_user_docs(&docs_snap);
                user_docs.set(docs_snap);
            } else {
                save_user_docs(&latest_docs.borrow());
            }
            if let Some(nav) = (*pending_untitled_nav).clone() {
                pending_untitled_nav.set(None);
                execute_nav.emit(nav);
            }
        })
    };

    let on_untitled_discard = {
        let latest_slot = latest_slot.clone();
        let latest_docs = latest_docs.clone();
        let user_docs = user_docs.clone();
        let pending_untitled_nav = pending_untitled_nav.clone();
        let execute_nav = execute_nav.clone();
        Callback::from(move |_| {
            let cur_slot = latest_slot.borrow().clone();
            let snap = {
                let mut docs = latest_docs.borrow_mut();
                docs.retain(|d| d.id != cur_slot);
                docs.clone()
            };
            save_user_docs(&snap);
            user_docs.set(snap);
            if let Some(nav) = (*pending_untitled_nav).clone() {
                pending_untitled_nav.set(None);
                execute_nav.emit(nav);
            }
        })
    };

    // Import conflict modal actions
    let on_import_overwrite = {
        let import_conflict = import_conflict.clone();
        let latest_docs = latest_docs.clone();
        let user_docs = user_docs.clone();
        let load_slot = load_slot.clone();
        Callback::from(move |_| {
            let Some(conflict) = (*import_conflict).clone() else {
                return;
            };
            let snap = {
                let mut docs = latest_docs.borrow_mut();
                if let Some(d) = docs.iter_mut().find(|x| x.id == conflict.existing_id) {
                    d.code = conflict.content.clone();
                    d.updated_at = js_sys::Date::now();
                }
                docs.clone()
            };
            save_user_docs(&snap);
            user_docs.set(snap);
            import_conflict.set(None);
            load_slot.emit((conflict.existing_id, conflict.content));
        })
    };

    let on_import_keep_copy = {
        let import_conflict = import_conflict.clone();
        let latest_docs = latest_docs.clone();
        let user_docs = user_docs.clone();
        let load_slot = load_slot.clone();
        Callback::from(move |_| {
            let Some(conflict) = (*import_conflict).clone() else {
                return;
            };
            let existing_names: Vec<String> = latest_docs
                .borrow()
                .iter()
                .map(UserDoc::display_name)
                .collect();
            let unique_name = next_unique_name(&conflict.name, &existing_names);
            let final_code = set_script_name(&conflict.content, &unique_name);
            let id = new_doc_id();
            let snap = {
                let mut docs = latest_docs.borrow_mut();
                docs.insert(
                    0,
                    UserDoc {
                        id: id.clone(),
                        code: final_code.clone(),
                        updated_at: js_sys::Date::now(),
                    },
                );
                docs.clone()
            };
            save_user_docs(&snap);
            user_docs.set(snap);
            import_conflict.set(None);
            load_slot.emit((id, final_code));
        })
    };

    // Helper used by both "Save Name" and "Download .rhai" inside the Save modal
    let apply_save_name = {
        let latest_code = latest_code.clone();
        let latest_slot = latest_slot.clone();
        let latest_docs = latest_docs.clone();
        let user_docs = user_docs.clone();
        let active_slot = active_slot.clone();
        let save_name_input = save_name_input.clone();
        move || -> String {
            let desired_name = (*save_name_input).clone();
            let updated_code = {
                let cur = latest_code.borrow();
                set_script_name(&cur, &desired_name)
            };
            *latest_code.borrow_mut() = updated_code.clone();
            bridge::set_editor_code(&updated_code);

            let (_, docs_snap, slot_snap) =
                upsert_active_doc(&latest_slot, &latest_docs, &updated_code);
            save_user_docs(&docs_snap);
            save_active_slot(&slot_snap);
            user_docs.set(docs_snap);
            active_slot.set(slot_snap);
            updated_code
        }
    };

    let on_save_apply = {
        let apply = apply_save_name.clone();
        let show_save_modal = show_save_modal.clone();
        Callback::from(move |e: SubmitEvent| {
            e.prevent_default();
            let _ = apply();
            show_save_modal.set(false);
        })
    };

    let on_save_download = {
        let apply = apply_save_name;
        let save_name_input = save_name_input.clone();
        let show_save_modal = show_save_modal.clone();
        Callback::from(move |_| {
            let code = apply();
            let stem = sanitize_filename_stem(Some(save_name_input.as_str()));
            let fname = format!("{stem}.rhai");
            bridge::download_text_file(&fname, &code, "text/plain;charset=utf-8");
            show_save_modal.set(false);
        })
    };

    let on_delete_slot = {
        let latest_slot = latest_slot.clone();
        let latest_docs = latest_docs.clone();
        let user_docs = user_docs.clone();
        let load_slot = load_slot.clone();
        let show_save_modal = show_save_modal.clone();
        Callback::from(move |_| {
            let cur_id = latest_slot.borrow().clone();
            if !is_user_slot(&cur_id) {
                return;
            }
            let (next_slot, next_code, snap) = {
                let mut docs = latest_docs.borrow_mut();
                docs.retain(|d| d.id != cur_id);
                let snap = docs.clone();
                if let Some(first) = docs.first() {
                    (first.id.clone(), first.code.clone(), snap)
                } else {
                    (
                        example_slot_id(EXAMPLES[0].id),
                        EXAMPLES[0].code.to_string(),
                        snap,
                    )
                }
            };
            save_user_docs(&snap);
            user_docs.set(snap);
            show_save_modal.set(false);
            load_slot.emit((next_slot, next_code));
        })
    };

    let on_param_update = {
        let latest_code = latest_code.clone();
        let latest_slot = latest_slot.clone();
        let latest_docs = latest_docs.clone();
        let user_docs = user_docs.clone();
        let active_slot = active_slot.clone();
        let latest_quality = latest_quality.clone();
        let latest_params = latest_params.clone();
        let params = params.clone();
        let param_timer = param_timer.clone();
        let eval_timer = eval_timer.clone();
        let autosave_timer = autosave_timer.clone();
        Callback::from(move |(name, new_val, is_int): (String, f64, bool)| {
            if !new_val.is_finite() {
                return;
            }
            let updated = {
                let cur = latest_code.borrow();
                update_param_in_script(&cur, &name, new_val, is_int)
            };
            *latest_code.borrow_mut() = updated.clone();

            // Fork from Example -> Untitled user slot on slider tweak, and autosave
            let was_example = !is_user_slot(&latest_slot.borrow());
            let (meta_changed, docs_snap, slot_snap) =
                upsert_active_doc(&latest_slot, &latest_docs, &updated);
            if meta_changed || was_example {
                save_user_docs(&docs_snap);
                save_active_slot(&slot_snap);
                user_docs.set(docs_snap);
                active_slot.set(slot_snap);
            } else {
                let ld_save = latest_docs.clone();
                *autosave_timer.borrow_mut() = Some(Timeout::new(400, move || {
                    save_user_docs(&ld_save.borrow());
                }));
            }

            let parsed = parse_params(&updated);
            *latest_params.borrow_mut() = parsed.clone();
            params.set(parsed);
            bridge::set_editor_code(&updated);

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
                if !src.trim().is_empty() {
                    bridge::request_eval(&src, q, false);
                }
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
            if src.trim().is_empty() {
                bridge::clear_scene();
            } else {
                bridge::request_eval(&src, *quality, false);
            }
        })
    };

    let on_cancel_click = Callback::from(|_| {
        bridge::cancel_eval();
    });

    let on_export_step = {
        let latest_code = latest_code.clone();
        let latest_slot = latest_slot.clone();
        Callback::from(move |_| {
            let src = latest_code.borrow().clone();
            let stem = export_stem_for_slot(&latest_slot.borrow(), &src);
            bridge::request_export_step(&src, &format!("{stem}.step"));
        })
    };

    let on_export_stl = {
        let latest_code = latest_code.clone();
        let latest_slot = latest_slot.clone();
        let quality = quality.clone();
        Callback::from(move |_| {
            let src = latest_code.borrow().clone();
            let stem = export_stem_for_slot(&latest_slot.borrow(), &src);
            bridge::request_export_stl(&src, *quality, &format!("{stem}.stl"));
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
        docs_api
            .iter()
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
    let on_user_doc = is_user_slot(&active_slot);

    let raw_doc_names: Vec<String> = user_docs.iter().map(UserDoc::display_name).collect();
    let user_doc_labels = disambiguate_names(&raw_doc_names);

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

                    <select
                        class="select slot-select"
                        value={(*active_slot).clone()}
                        onchange={on_slot_change}
                        title="Switch between your saved scripts and built-in examples"
                    >
                        { if !user_docs.is_empty() {
                            html! {
                                <optgroup label="My Scripts">
                                    { for user_docs.iter().zip(user_doc_labels.iter()).map(|(doc, label)| {
                                        html! {
                                            <option value={doc.id.clone()} selected={*active_slot == doc.id}>
                                                {label}
                                            </option>
                                        }
                                    }) }
                                </optgroup>
                            }
                        } else {
                            html! {}
                        }}
                        <optgroup label="Examples">
                            { for EXAMPLES.iter().map(|ex| {
                                let sid = example_slot_id(ex.id);
                                html! {
                                    <option value={sid.clone()} selected={*active_slot == sid}>
                                        {ex.title}
                                    </option>
                                }
                            }) }
                        </optgroup>
                    </select>

                    <button class="btn" onclick={on_new_click} title="Create a new empty Untitled script">
                        {"+ New"}
                    </button>

                    <button
                        class="btn"
                        onclick={{
                            let osd = open_save_dialog.clone();
                            Callback::from(move |_| osd.emit(()))
                        }}
                        title="Rename script slot or download .rhai file (Ctrl/Cmd + S)"
                    >
                        {"Save"}
                    </button>

                    <button class="btn" onclick={on_import_click} title="Import a .rhai script from disk">
                        {"Import"}
                    </button>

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

            { if *show_save_modal {
                html! {
                    <div
                        class="modal-backdrop"
                        onclick={{
                            let ssm = show_save_modal.clone();
                            Callback::from(move |_| ssm.set(false))
                        }}
                    >
                        <div
                            class="modal-card"
                            onclick={Callback::from(|e: MouseEvent| e.stop_propagation())}
                        >
                            <div class="modal-header">
                                <span>{"Save Script"}</span>
                                <button
                                    class="modal-close"
                                    onclick={{
                                        let ssm = show_save_modal.clone();
                                        Callback::from(move |_| ssm.set(false))
                                    }}
                                >{"✕"}</button>
                            </div>

                            <form class="modal-body" onsubmit={on_save_apply}>
                                <label class="modal-label">{"Script Name"}</label>
                                <input
                                    class="modal-input"
                                    type="text"
                                    placeholder="Untitled"
                                    autofocus=true
                                    value={(*save_name_input).clone()}
                                    oninput={{
                                        let sni = save_name_input.clone();
                                        Callback::from(move |e: InputEvent| {
                                            if let Some(inp) = e.target_dyn_into::<HtmlInputElement>() {
                                                sni.set(inp.value());
                                            }
                                        })
                                    }}
                                />
                                <div class="modal-hint">
                                    {"Saved as "}
                                    <code>{"// @name: ..."}</code>
                                    {" at the top of the script and autosaved to browser storage. Leave blank for Untitled."}
                                </div>

                                <div class="modal-actions">
                                    <div class="modal-actions-left">
                                        { if on_user_doc {
                                            html! {
                                                <button
                                                    type="button"
                                                    class="btn btn-danger"
                                                    onclick={on_delete_slot}
                                                    title="Remove this saved slot from browser storage"
                                                >
                                                    {"Delete Slot"}
                                                </button>
                                            }
                                        } else {
                                            html! {}
                                        }}
                                    </div>
                                    <div class="modal-actions-right">
                                        <button
                                            type="button"
                                            class="btn"
                                            onclick={on_save_download}
                                            title="Download script as a .rhai file"
                                        >
                                            {"⬇ Download .rhai"}
                                        </button>
                                        <button type="submit" class="btn btn-primary">
                                            {"Save Name"}
                                        </button>
                                    </div>
                                </div>
                            </form>
                        </div>
                    </div>
                }
            } else { html! {} } }

            { if pending_untitled_nav.is_some() {
                html! {
                    <div
                        class="modal-backdrop"
                        onclick={{
                            let pun = pending_untitled_nav.clone();
                            Callback::from(move |_| pun.set(None))
                        }}
                    >
                        <div
                            class="modal-card"
                            onclick={Callback::from(|e: MouseEvent| e.stop_propagation())}
                        >
                            <div class="modal-header">
                                <span>{"Unsaved Untitled Script"}</span>
                                <button
                                    class="modal-close"
                                    onclick={{
                                        let pun = pending_untitled_nav.clone();
                                        Callback::from(move |_| pun.set(None))
                                    }}
                                >{"✕"}</button>
                            </div>

                            <form class="modal-body" onsubmit={on_untitled_save_continue}>
                                <div class="modal-hint">
                                    {"This script is still unnamed. Give it a name to save it, leave blank to keep it as Untitled, or discard your changes."}
                                </div>
                                <label class="modal-label">{"Script Name"}</label>
                                <input
                                    class="modal-input"
                                    type="text"
                                    placeholder="e.g. Motor Mount (or leave blank to keep Untitled)"
                                    autofocus=true
                                    value={(*untitled_name_input).clone()}
                                    oninput={{
                                        let uni = untitled_name_input.clone();
                                        Callback::from(move |e: InputEvent| {
                                            if let Some(inp) = e.target_dyn_into::<HtmlInputElement>() {
                                                uni.set(inp.value());
                                            }
                                        })
                                    }}
                                />

                                <div class="modal-actions">
                                    <div class="modal-actions-left">
                                        <button
                                            type="button"
                                            class="btn btn-danger"
                                            onclick={on_untitled_discard}
                                        >
                                            {"Discard"}
                                        </button>
                                    </div>
                                    <div class="modal-actions-right">
                                        <button
                                            type="button"
                                            class="btn"
                                            onclick={{
                                                let pun = pending_untitled_nav.clone();
                                                Callback::from(move |_| pun.set(None))
                                            }}
                                        >
                                            {"Cancel"}
                                        </button>
                                        <button type="submit" class="btn btn-primary">
                                            { if untitled_name_input.trim().is_empty() {
                                                "Keep Untitled"
                                            } else {
                                                "Save & Switch"
                                            }}
                                        </button>
                                    </div>
                                </div>
                            </form>
                        </div>
                    </div>
                }
            } else { html! {} } }

            { if let Some(ref conflict) = *import_conflict {
                html! {
                    <div
                        class="modal-backdrop"
                        onclick={{
                            let ic = import_conflict.clone();
                            Callback::from(move |_| ic.set(None))
                        }}
                    >
                        <div
                            class="modal-card"
                            onclick={Callback::from(|e: MouseEvent| e.stop_propagation())}
                        >
                            <div class="modal-header">
                                <span>{"Script Already Exists"}</span>
                                <button
                                    class="modal-close"
                                    onclick={{
                                        let ic = import_conflict.clone();
                                        Callback::from(move |_| ic.set(None))
                                    }}
                                >{"✕"}</button>
                            </div>

                            <div class="modal-body">
                                <div class="modal-hint">
                                    {"A saved script named "}
                                    <strong>{format!("“{}”", conflict.name)}</strong>
                                    {" already exists in My Scripts. Overwrite it, or import as a numbered copy?"}
                                </div>

                                <div class="modal-actions">
                                    <div class="modal-actions-left">
                                        <button
                                            type="button"
                                            class="btn"
                                            onclick={{
                                                let ic = import_conflict.clone();
                                                Callback::from(move |_| ic.set(None))
                                            }}
                                        >
                                            {"Cancel"}
                                        </button>
                                    </div>
                                    <div class="modal-actions-right">
                                        <button
                                            type="button"
                                            class="btn"
                                            onclick={on_import_keep_copy}
                                        >
                                            {"Import as Copy"}
                                        </button>
                                        <button
                                            type="button"
                                            class="btn btn-primary"
                                            onclick={on_import_overwrite}
                                        >
                                            {"Overwrite"}
                                        </button>
                                    </div>
                                </div>
                            </div>
                        </div>
                    </div>
                }
            } else { html! {} } }
        </div>
    }
}

fn main() {
    console_error_panic_hook::set_once();
    yew::Renderer::<App>::new().render();
}

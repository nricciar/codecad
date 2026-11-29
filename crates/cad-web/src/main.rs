mod bridge;
mod storage;

use std::{cell::RefCell, collections::HashMap, rc::Rc};

use cad_core::{
    ApiDocEntry, CamSetupInfo, CamSimPlayer, CamStats, CamTimelinePayload, Diagnostic, ModelStats,
    SimFrameState, ToolLibraryEntry, api_docs, check_syntax, default_tool_library,
    disambiguate_names, examples::EXAMPLES, next_unique_name, parse_params, parse_script_name,
    sanitize_filename_stem, set_script_name, update_param_in_script,
};
use gloo_timers::callback::{Interval, Timeout};
use js_sys::{Float32Array, Uint32Array};
use storage::{
    UserDoc, example_slot_id, is_user_slot, load_active_slot, load_tool_library, load_user_docs,
    new_doc_id, save_active_slot, save_tool_library, save_user_docs,
};
use wasm_bindgen::{JsCast, closure::Closure};
use web_sys::{HtmlInputElement, HtmlSelectElement};
use yew::prelude::*;

#[derive(Clone, Copy, PartialEq, Eq)]
enum ViewMode {
    Cad,
    Cam,
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum BottomTab {
    Params,
    Problems,
    Faces,
    Gcode,
    Console,
}

fn format_mmss(secs: f64) -> String {
    let s = secs.max(0.0).round() as u64;
    let m = s / 60;
    let r = s % 60;
    format!("{m}:{r:02}")
}

fn push_cam_player_frame(
    player: &mut CamSimPlayer,
    tools_json: &HashMap<u32, String>,
    t: f64,
    force_mesh: bool,
) -> (SimFrameState, String) {
    let frame = player.seek(t);
    if frame.mesh_dirty || force_mesh {
        let mesh = player.build_stock_mesh();
        let pos = Float32Array::from(mesh.positions.as_slice());
        let nrm = Float32Array::from(mesh.normals.as_slice());
        let idx = Uint32Array::from(mesh.indices.as_slice());
        bridge::update_cam_stock_mesh(&pos, &nrm, &idx);
    }
    let tool_json = tools_json
        .get(&frame.tool_num)
        .map(String::as_str)
        .unwrap_or("");
    bridge::set_cam_cutter_state(
        frame.tool_pos[0],
        frame.tool_pos[1],
        frame.tool_pos[2],
        tool_json,
    );
    let op_label = player.op_label(frame.op_id).to_string();
    (frame, op_label)
}

const POST_OPTIONS: &[(&str, &str)] = &[
    ("grbl", "Grbl"),
    ("fluidnc", "FluidNC"),
    ("grblhal", "grblHAL"),
    ("linuxcnc", "LinuxCNC"),
    ("fanuc", "Fanuc"),
    ("haas", "Haas"),
    ("okuma", "Okuma OSP"),
];

const TOOL_KIND_OPTIONS: &[(&str, &str)] = &[
    ("end_mill", "Flat End Mill"),
    ("ball_mill", "Ball Nose"),
    ("bull_mill", "Bull Nose"),
    ("drill", "Twist Drill"),
    ("chamfer_mill", "Chamfer Mill"),
    ("face_mill", "Face Mill"),
    ("v_bit", "V-Bit"),
];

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

    // CAM View, Multi-Setup & Central Tool Library state (zero computation while in CAD View!)
    let tool_library = use_state(load_tool_library);
    let show_tools_modal = use_state(|| false);
    let selected_tool_idx = use_state(|| 0usize);
    let tool_import_err = use_state(String::new);

    let view_mode = use_state(|| ViewMode::Cad);
    let has_cam = use_state(|| false);
    let cam_op_count = use_state(|| 0u32);
    let cam_setups = use_state(Vec::<CamSetupInfo>::new);
    let active_cam_setup = use_state(|| 0usize);
    let cam_building = use_state(|| false);
    let cam_ok = use_state(|| true);
    let cam_build_ms = use_state(|| 0.0f64);
    let cam_post = use_state(|| "grbl".to_string());
    let cam_gcode = use_state(String::new);
    let cam_stats = use_state(CamStats::default);
    let cam_diags = use_state(Vec::<Diagnostic>::new);
    let cam_show_stock = use_state(|| true);
    let cam_show_ghost = use_state(|| true);
    let cam_show_toolpath = use_state(|| true);
    let cam_show_cutter = use_state(|| true);
    let cam_playing = use_state(|| false);
    let cam_speed = use_state(|| 20.0f64);
    let cam_time_s = use_state(|| 0.0f64);
    let cam_total_s = use_state(|| 0.0f64);
    let cam_active_op = use_state(String::new);
    let cam_active_tool = use_state(|| 1u32);
    let cam_tool_xyz = use_state(|| [0.0f32; 3]);
    let cam_copied = use_state(|| false);

    let cam_player = use_mut_ref(|| None::<CamSimPlayer>);
    let cam_tools_json = use_mut_ref(HashMap::<u32, String>::new);
    let cam_built_code = use_mut_ref(String::new);
    let latest_view_mode = use_mut_ref(|| ViewMode::Cad);
    let latest_cam_post = use_mut_ref(|| "grbl".to_string());
    let latest_cam_setup = use_mut_ref(|| 0usize);
    let latest_cam_time = use_mut_ref(|| 0.0f64);
    let latest_cam_speed = use_mut_ref(|| 20.0f64);
    let latest_tool_lib = use_mut_ref(|| (*tool_library).clone());

    *latest_view_mode.borrow_mut() = *view_mode;
    *latest_cam_post.borrow_mut() = (*cam_post).clone();
    *latest_cam_setup.borrow_mut() = *active_cam_setup;
    *latest_cam_time.borrow_mut() = *cam_time_s;
    *latest_cam_speed.borrow_mut() = *cam_speed;
    *latest_tool_lib.borrow_mut() = (*tool_library).clone();

    let left_pct = use_state(|| 46.0f64);
    let dragging = use_state(|| false);

    let editor_ref = use_node_ref();
    let viewport_ref = use_node_ref();
    let slot_select_ref = use_node_ref();
    let post_select_ref = use_node_ref();
    let setup_select_ref = use_node_ref();
    let tool_kind_select_ref = use_node_ref();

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

        let has_cam = has_cam.clone();
        let cam_op_count = cam_op_count.clone();
        let cam_setups = cam_setups.clone();
        let active_cam_setup = active_cam_setup.clone();
        let cam_building = cam_building.clone();
        let cam_ok = cam_ok.clone();
        let cam_build_ms = cam_build_ms.clone();
        let cam_post = cam_post.clone();
        let cam_gcode = cam_gcode.clone();
        let cam_stats = cam_stats.clone();
        let cam_diags = cam_diags.clone();
        let cam_playing = cam_playing.clone();
        let cam_time_s = cam_time_s.clone();
        let cam_total_s = cam_total_s.clone();
        let cam_active_op = cam_active_op.clone();
        let cam_active_tool = cam_active_tool.clone();
        let cam_tool_xyz = cam_tool_xyz.clone();
        let cam_player = cam_player.clone();
        let cam_tools_json = cam_tools_json.clone();
        let cam_built_code = cam_built_code.clone();
        let latest_view_mode = latest_view_mode.clone();
        let latest_cam_post = latest_cam_post.clone();
        let latest_cam_setup = latest_cam_setup.clone();
        let latest_tool_lib = latest_tool_lib.clone();

        use_effect_with(*bridge_ready, move |ready| {
            if *ready && let (Some(ed_el), Some(vp_el)) = (editor_ref.cast(), viewport_ref.cast()) {
                let initial = latest_code.borrow().clone();
                if let Ok(lib_json) = serde_json::to_string(&*latest_tool_lib.borrow()) {
                    bridge::set_tool_library_json(&lib_json);
                }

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
                let hc = has_cam.clone();
                let coc = cam_op_count.clone();
                let cset_eval = cam_setups.clone();
                let cp_eval = cam_post.clone();
                let on_eval_done = Closure::<
                    dyn FnMut(bool, f64, String, String, String, String, String),
                >::new(
                    move |ok: bool,
                          ms: f64,
                          diags_json: String,
                          logs_json: String,
                          faces_json: String,
                          stats_json: String,
                          cam_meta_json: String| {
                        eo.set(ok);
                        em.set(ms);
                        if let Ok(meta) = serde_json::from_str::<serde_json::Value>(&cam_meta_json)
                        {
                            let script_has_cam = meta
                                .get("has_cam")
                                .and_then(|v| v.as_bool())
                                .unwrap_or(false);
                            let script_cam_ops =
                                meta.get("cam_op_count")
                                    .and_then(|v| v.as_u64())
                                    .unwrap_or(0) as u32;
                            let default_post = meta
                                .get("cam_default_post")
                                .and_then(|v| v.as_str())
                                .unwrap_or("grbl");
                            let parsed_setups: Vec<CamSetupInfo> = meta
                                .get("cam_setups")
                                .and_then(|v| serde_json::from_value(v.clone()).ok())
                                .unwrap_or_default();
                            hc.set(script_has_cam);
                            coc.set(script_cam_ops);
                            cset_eval.set(parsed_setups);
                            if script_has_cam && !default_post.is_empty() {
                                cp_eval.set(default_post.to_string());
                            }
                        }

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

                let cb_busy = cam_building.clone();
                let on_cam_busy = Closure::<dyn FnMut(bool)>::new(move |busy: bool| {
                    cb_busy.set(busy);
                });

                let co = cam_ok.clone();
                let cms = cam_build_ms.clone();
                let cpost = cam_post.clone();
                let cset_cam = cam_setups.clone();
                let cact_cam = active_cam_setup.clone();
                let cgc = cam_gcode.clone();
                let cdiags = cam_diags.clone();
                let cstats = cam_stats.clone();
                let cplay = cam_playing.clone();
                let ctime = cam_time_s.clone();
                let ctot = cam_total_s.clone();
                let cop = cam_active_op.clone();
                let ctool = cam_active_tool.clone();
                let cxyz = cam_tool_xyz.clone();
                let cplayer = cam_player.clone();
                let ctjson = cam_tools_json.clone();
                let cbuilt = cam_built_code.clone();
                let lc_cam = latest_code.clone();
                let at_cam = active_tab.clone();
                let on_cam_done = Closure::<
                    dyn FnMut(bool, f64, String, String, String, String, String),
                >::new(
                    move |ok: bool,
                          ms: f64,
                          meta_json: String,
                          gcode: String,
                          diags_json: String,
                          stats_json: String,
                          timeline_json: String| {
                        co.set(ok);
                        cms.set(ms);
                        if let Ok(meta) = serde_json::from_str::<serde_json::Value>(&meta_json) {
                            if let Some(pk) = meta.get("post_kind").and_then(|v| v.as_str()) {
                                cpost.set(pk.to_string());
                            }
                            if let Some(idx) = meta.get("setup_index").and_then(|v| v.as_u64()) {
                                cact_cam.set(idx as usize);
                            }
                            if let Some(setups_val) = meta.get("setups")
                                && let Ok(parsed_setups) =
                                    serde_json::from_value::<Vec<CamSetupInfo>>(setups_val.clone())
                            {
                                cset_cam.set(parsed_setups);
                            }
                        }
                        cgc.set(gcode);
                        cplay.set(false);
                        *cbuilt.borrow_mut() = lc_cam.borrow().clone();

                        let parsed_diags: Vec<Diagnostic> =
                            serde_json::from_str(&diags_json).unwrap_or_default();
                        let has_err = parsed_diags.iter().any(|d| d.severity == "error");
                        cdiags.set(parsed_diags);

                        let parsed_stats: CamStats =
                            serde_json::from_str(&stats_json).unwrap_or_default();
                        cstats.set(parsed_stats);

                        if let Ok(tl) = serde_json::from_str::<CamTimelinePayload>(&timeline_json) {
                            let mut tmap = HashMap::new();
                            for t in &tl.tools {
                                if let Ok(s) = serde_json::to_string(t) {
                                    tmap.insert(t.number, s);
                                }
                            }
                            let mut player = CamSimPlayer::new(tl);
                            let total = player.total_time_s();
                            // Position cutter at end of job (worker already transferred final stock mesh!)
                            let frame = player.seek(total);
                            let op_lbl = player.op_label(frame.op_id).to_string();
                            let tool_js =
                                tmap.get(&frame.tool_num).map(String::as_str).unwrap_or("");
                            bridge::set_cam_cutter_state(
                                frame.tool_pos[0],
                                frame.tool_pos[1],
                                frame.tool_pos[2],
                                tool_js,
                            );
                            ctot.set(total);
                            ctime.set(total);
                            cop.set(op_lbl);
                            ctool.set(frame.tool_num);
                            cxyz.set(frame.tool_pos);
                            *ctjson.borrow_mut() = tmap;
                            *cplayer.borrow_mut() = Some(player);
                        } else {
                            *cplayer.borrow_mut() = None;
                            ctot.set(0.0);
                            ctime.set(0.0);
                        }

                        if has_err {
                            at_cam.set(BottomTab::Problems);
                        }
                    },
                );

                let cpost_r = cam_post.clone();
                let cgc_r = cam_gcode.clone();
                let cstats_r = cam_stats.clone();
                let cdiags_r = cam_diags.clone();
                let on_repost_done = Closure::<dyn FnMut(bool, String, String, String)>::new(
                    move |ok: bool, post_kind: String, gcode: String, err: String| {
                        if ok {
                            let lines = gcode.lines().count();
                            cpost_r.set(post_kind);
                            cgc_r.set(gcode);
                            let mut s = (*cstats_r).clone();
                            s.gcode_lines = lines;
                            cstats_r.set(s);
                        } else if !err.is_empty() {
                            cdiags_r.set(vec![Diagnostic {
                                line: 1,
                                col: 1,
                                severity: "error".into(),
                                message: err,
                            }]);
                        }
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
                bridge::set_cam_callbacks(&on_cam_busy, &on_cam_done, &on_repost_done);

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
                let lvm2 = latest_view_mode.clone();
                let lcp2 = latest_cam_post.clone();
                let lcs2 = latest_cam_setup.clone();
                let on_run_shortcut = Closure::<dyn FnMut()>::new(move || {
                    *et2.borrow_mut() = None;
                    let src = lc2.borrow().clone();
                    let q = *lq2.borrow();
                    if src.trim().is_empty() {
                        bridge::clear_scene();
                    } else {
                        bridge::request_eval(&src, q, false);
                        if *lvm2.borrow() == ViewMode::Cam {
                            bridge::request_build_cam(&src, *lcs2.borrow(), &lcp2.borrow());
                        }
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
                holder.push(Box::new(on_cam_busy));
                holder.push(Box::new(on_cam_done));
                holder.push(Box::new(on_repost_done));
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

    // Show viewport loading indicator only if a CAD or CAM build takes >150ms
    {
        let show_vp_loader = show_vp_loader.clone();
        let build_elapsed_ds = build_elapsed_ds.clone();
        use_effect_with((*is_building, *cam_building), move |&(cad_b, cam_b)| {
            let mut delay_timer = None;
            let mut tick_interval = None;
            if cad_b || cam_b {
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

    // Keep controlled <select> DOM `.value` properties in sync with Yew state
    // (HTML <select> ignores attribute updates to `value` / `option[selected]` once mutated).
    {
        let slot_select_ref = slot_select_ref.clone();
        use_effect_with(
            (
                (*active_slot).clone(),
                user_docs.len(),
                pending_untitled_nav.is_some(),
            ),
            move |(slot, _, _)| {
                if let Some(sel) = slot_select_ref.cast::<HtmlSelectElement>() {
                    sel.set_value(slot);
                }
                || ()
            },
        );
    }
    {
        let post_select_ref = post_select_ref.clone();
        use_effect_with(((*cam_post).clone(), *view_mode), move |(post, _)| {
            if let Some(sel) = post_select_ref.cast::<HtmlSelectElement>() {
                sel.set_value(post);
            }
            || ()
        });
    }
    {
        let setup_select_ref = setup_select_ref.clone();
        use_effect_with(
            (*active_cam_setup, cam_setups.len(), *view_mode),
            move |&(idx, _, _)| {
                if let Some(sel) = setup_select_ref.cast::<HtmlSelectElement>() {
                    sel.set_value(&idx.to_string());
                }
                || ()
            },
        );
    }
    {
        let tool_kind_select_ref = tool_kind_select_ref.clone();
        let active_kind = tool_library
            .get((*selected_tool_idx).min(tool_library.len().saturating_sub(1)))
            .map(|t| t.kind.clone())
            .unwrap_or_default();
        use_effect_with(
            (*show_tools_modal, *selected_tool_idx, active_kind),
            move |(open, _, kind)| {
                if *open && let Some(sel) = tool_kind_select_ref.cast::<HtmlSelectElement>() {
                    sel.set_value(kind);
                }
                || ()
            },
        );
    }

    // Sync Tool Library to localStorage and JS worker bridge
    {
        use_effect_with((*bridge_ready, (*tool_library).clone()), |(ready, lib)| {
            save_tool_library(lib);
            if *ready && let Ok(json) = serde_json::to_string(lib) {
                bridge::set_tool_library_json(&json);
            }
            || ()
        });
    }

    // Sync CAD vs CAM viewport mode and trigger on-demand CAM build when entering CAM View
    {
        let latest_code = latest_code.clone();
        let cam_built_code = cam_built_code.clone();
        let cam_playing = cam_playing.clone();
        let latest_cam_setup = latest_cam_setup.clone();
        use_effect_with((*bridge_ready, *view_mode), move |&(ready, mode)| {
            if ready {
                match mode {
                    ViewMode::Cad => {
                        cam_playing.set(false);
                        bridge::set_viewport_mode("cad");
                    }
                    ViewMode::Cam => {
                        bridge::set_viewport_mode("cam");
                        let src = latest_code.borrow().clone();
                        if !src.trim().is_empty() && *cam_built_code.borrow() != src {
                            // Use empty post override on fresh build so the script's own `post:` option wins
                            bridge::request_build_cam(&src, *latest_cam_setup.borrow(), "");
                        }
                    }
                }
            }
            || ()
        });
    }

    // Sync CAM viewport visibility toggles
    {
        use_effect_with(
            (
                *bridge_ready,
                *cam_show_stock,
                *cam_show_ghost,
                *cam_show_toolpath,
                *cam_show_cutter,
                *show_grid,
            ),
            |&(ready, stock, ghost, toolpath, cutter, grid)| {
                if ready {
                    bridge::set_cam_options(stock, ghost, toolpath, cutter, grid);
                }
                || ()
            },
        );
    }

    // Live 30fps subtractive simulation playback driver (runs CamSimPlayer in WASM)
    {
        let cam_player = cam_player.clone();
        let cam_tools_json = cam_tools_json.clone();
        let latest_cam_time = latest_cam_time.clone();
        let latest_cam_speed = latest_cam_speed.clone();
        let cam_time_s = cam_time_s.clone();
        let cam_playing = cam_playing.clone();
        let cam_active_op = cam_active_op.clone();
        let cam_active_tool = cam_active_tool.clone();
        let cam_tool_xyz = cam_tool_xyz.clone();

        use_effect_with((*cam_playing, *view_mode), move |&(playing, mode)| {
            let mut interval = None;
            if playing && mode == ViewMode::Cam {
                let cp = cam_player.clone();
                let ctj = cam_tools_json.clone();
                let lct = latest_cam_time.clone();
                let lcs = latest_cam_speed.clone();
                let cts = cam_time_s.clone();
                let cpl = cam_playing.clone();
                let cop = cam_active_op.clone();
                let ctl = cam_active_tool.clone();
                let cxyz = cam_tool_xyz.clone();

                interval = Some(Interval::new(33, move || {
                    let mut guard = cp.borrow_mut();
                    let Some(player) = guard.as_mut() else {
                        cpl.set(false);
                        return;
                    };
                    let total = player.total_time_s();
                    if total <= 0.0 {
                        cpl.set(false);
                        return;
                    }
                    let next_t = (*lct.borrow() + 0.033 * *lcs.borrow()).min(total);
                    *lct.borrow_mut() = next_t;
                    let (frame, op_lbl) =
                        push_cam_player_frame(player, &ctj.borrow(), next_t, false);
                    cts.set(frame.time_s);
                    cop.set(op_lbl);
                    ctl.set(frame.tool_num);
                    cxyz.set(frame.tool_pos);
                    if next_t >= total - 1e-4 {
                        cpl.set(false);
                    }
                }));
            }
            move || {
                drop(interval);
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
        let view_mode = view_mode.clone();
        let latest_view_mode = latest_view_mode.clone();
        let cam_playing = cam_playing.clone();
        let cam_player = cam_player.clone();
        let cam_built_code = cam_built_code.clone();
        let cam_diags = cam_diags.clone();
        let cam_gcode = cam_gcode.clone();
        let cam_stats = cam_stats.clone();
        let cam_time_s = cam_time_s.clone();
        let cam_total_s = cam_total_s.clone();
        let cam_setups = cam_setups.clone();
        let active_cam_setup = active_cam_setup.clone();
        let latest_cam_setup = latest_cam_setup.clone();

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

            // Reset stale CAM simulation state when loading a different script
            cam_playing.set(false);
            *cam_player.borrow_mut() = None;
            *cam_built_code.borrow_mut() = String::new();
            *latest_cam_setup.borrow_mut() = 0;
            active_cam_setup.set(0);
            cam_setups.set(Vec::new());
            cam_diags.set(Vec::new());
            cam_gcode.set(String::new());
            cam_stats.set(CamStats::default());
            cam_time_s.set(0.0);
            cam_total_s.set(0.0);
            bridge::clear_cam_scene();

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
                view_mode.set(ViewMode::Cad);
            } else {
                let q = *latest_quality.borrow();
                bridge::request_eval(&src, q, true);
                if *latest_view_mode.borrow() == ViewMode::Cam {
                    if src.contains("show_cam") || src.contains("cam_job") {
                        bridge::request_build_cam(&src, 0, "");
                    } else {
                        view_mode.set(ViewMode::Cad);
                    }
                }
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
        let view_mode = view_mode.clone();
        let cam_post = cam_post.clone();
        let active_cam_setup = active_cam_setup.clone();
        Callback::from(move |_| {
            *eval_timer.borrow_mut() = None;
            let src = latest_code.borrow().clone();
            if src.trim().is_empty() {
                bridge::clear_scene();
            } else {
                bridge::request_eval(&src, *quality, false);
                if *view_mode == ViewMode::Cam {
                    bridge::request_build_cam(&src, *active_cam_setup, &cam_post);
                }
            }
        })
    };

    let on_select_setup = {
        let active_cam_setup = active_cam_setup.clone();
        let latest_cam_setup = latest_cam_setup.clone();
        let cam_playing = cam_playing.clone();
        let latest_code = latest_code.clone();
        let cam_post = cam_post.clone();
        Callback::from(move |idx: usize| {
            cam_playing.set(false);
            *latest_cam_setup.borrow_mut() = idx;
            active_cam_setup.set(idx);
            let src = latest_code.borrow().clone();
            if !src.trim().is_empty() {
                bridge::request_build_cam(&src, idx, &cam_post);
            }
        })
    };

    let on_post_change = {
        let cam_post = cam_post.clone();
        Callback::from(move |e: Event| {
            if let Some(sel) = e.target_dyn_into::<HtmlSelectElement>() {
                let val = sel.value();
                cam_post.set(val.clone());
                bridge::request_repost_cam(&val);
            }
        })
    };

    let on_export_gcode = {
        let cam_gcode = cam_gcode.clone();
        let cam_post = cam_post.clone();
        let cam_setups = cam_setups.clone();
        let active_cam_setup = active_cam_setup.clone();
        let latest_slot = latest_slot.clone();
        let latest_code = latest_code.clone();
        Callback::from(move |_| {
            if cam_gcode.is_empty() {
                return;
            }
            let src = latest_code.borrow().clone();
            let stem = export_stem_for_slot(&latest_slot.borrow(), &src);
            let ext = if *cam_post == "okuma" { "min" } else { "nc" };
            let filename = if cam_setups.len() > 1
                && let Some(s) = cam_setups.get(*active_cam_setup)
            {
                let setup_stem = sanitize_filename_stem(Some(&s.name));
                format!("{stem}_s{}_{setup_stem}_{}.{ext}", s.index + 1, *cam_post)
            } else {
                format!("{stem}_{}.{ext}", *cam_post)
            };
            bridge::download_text_file(&filename, &cam_gcode, "text/plain");
        })
    };

    // Tool Library modal actions
    let on_close_tools_modal = {
        let show_tools_modal = show_tools_modal.clone();
        let tool_library = tool_library.clone();
        let latest_code = latest_code.clone();
        let quality = quality.clone();
        let view_mode = view_mode.clone();
        let active_cam_setup = active_cam_setup.clone();
        let cam_post = cam_post.clone();
        let cam_built_code = cam_built_code.clone();
        Callback::from(move |_| {
            show_tools_modal.set(false);
            save_tool_library(&tool_library);
            if let Ok(json) = serde_json::to_string(&*tool_library) {
                bridge::set_tool_library_json(&json);
            }
            *cam_built_code.borrow_mut() = String::new();
            let src = latest_code.borrow().clone();
            if !src.trim().is_empty() {
                bridge::request_eval(&src, *quality, false);
                if *view_mode == ViewMode::Cam {
                    bridge::request_build_cam(&src, *active_cam_setup, &cam_post);
                }
            }
        })
    };

    let on_add_tool = {
        let tool_library = tool_library.clone();
        let selected_tool_idx = selected_tool_idx.clone();
        Callback::from(move |_| {
            let mut list = (*tool_library).clone();
            let next_num = list.iter().map(|t| t.number).max().unwrap_or(0) + 1;
            list.push(ToolLibraryEntry {
                number: next_num,
                name: format!("Tool {next_num}"),
                kind: "end_mill".into(),
                diameter: 6.0,
                flute_length: 18.0,
                length: 40.0,
                shank_diameter: 6.0,
                flutes: 3,
                corner_radius: 0.0,
                angle_deg: 90.0,
                tip_diameter: 0.0,
                tip_radius: 0.0,
                nominal_rpm: 12000.0,
                nominal_feed: 900.0,
                nominal_plunge_feed: 300.0,
            });
            let new_idx = list.len() - 1;
            tool_library.set(list);
            selected_tool_idx.set(new_idx);
        })
    };

    let on_delete_tool = {
        let tool_library = tool_library.clone();
        let selected_tool_idx = selected_tool_idx.clone();
        Callback::from(move |_| {
            let mut list = (*tool_library).clone();
            if list.len() <= 1 {
                return;
            }
            let idx = (*selected_tool_idx).min(list.len() - 1);
            list.remove(idx);
            let next_idx = idx.min(list.len().saturating_sub(1));
            tool_library.set(list);
            selected_tool_idx.set(next_idx);
        })
    };

    let on_reset_tools = {
        let tool_library = tool_library.clone();
        let selected_tool_idx = selected_tool_idx.clone();
        let tool_import_err = tool_import_err.clone();
        Callback::from(move |_| {
            tool_library.set(default_tool_library());
            selected_tool_idx.set(0);
            tool_import_err.set(String::new());
        })
    };

    let on_export_tools = {
        let tool_library = tool_library.clone();
        Callback::from(move |_| {
            if let Ok(json) = serde_json::to_string_pretty(&*tool_library) {
                bridge::download_text_file("codecad_tools.json", &json, "application/json");
            }
        })
    };

    let on_import_tools = {
        let tool_library = tool_library.clone();
        let selected_tool_idx = selected_tool_idx.clone();
        let tool_import_err = tool_import_err.clone();
        Callback::from(move |_| {
            let tl = tool_library.clone();
            let sti = selected_tool_idx.clone();
            let tie = tool_import_err.clone();
            let cb = Closure::<dyn FnMut(String, String)>::new(
                move |_fname: String, content: String| match serde_json::from_str::<
                    Vec<ToolLibraryEntry>,
                >(&content)
                {
                    Ok(parsed) if !parsed.is_empty() => {
                        tl.set(parsed);
                        sti.set(0);
                        tie.set(String::new());
                    }
                    Ok(_) => tie.set("Imported tool library JSON was empty.".into()),
                    Err(e) => tie.set(format!("Invalid tool library JSON: {e}")),
                },
            );
            bridge::open_text_file(&cb);
            cb.forget();
        })
    };

    let on_copy_gcode = {
        let cam_gcode = cam_gcode.clone();
        let cam_copied = cam_copied.clone();
        Callback::from(move |_| {
            if !cam_gcode.is_empty() {
                bridge::copy_text(&cam_gcode);
                cam_copied.set(true);
                let cc = cam_copied.clone();
                Timeout::new(1400, move || cc.set(false)).forget();
            }
        })
    };

    let seek_cam_to = {
        let cam_player = cam_player.clone();
        let cam_tools_json = cam_tools_json.clone();
        let latest_cam_time = latest_cam_time.clone();
        let cam_time_s = cam_time_s.clone();
        let cam_active_op = cam_active_op.clone();
        let cam_active_tool = cam_active_tool.clone();
        let cam_tool_xyz = cam_tool_xyz.clone();
        Callback::from(move |(target_t, force_mesh): (f64, bool)| {
            let mut guard = cam_player.borrow_mut();
            if let Some(player) = guard.as_mut() {
                let (frame, op_lbl) =
                    push_cam_player_frame(player, &cam_tools_json.borrow(), target_t, force_mesh);
                *latest_cam_time.borrow_mut() = frame.time_s;
                cam_time_s.set(frame.time_s);
                cam_active_op.set(op_lbl);
                cam_active_tool.set(frame.tool_num);
                cam_tool_xyz.set(frame.tool_pos);
            }
        })
    };

    let on_cam_play_toggle = {
        let cam_playing = cam_playing.clone();
        let cam_time_s = cam_time_s.clone();
        let cam_total_s = cam_total_s.clone();
        let seek_cam_to = seek_cam_to.clone();
        Callback::from(move |_| {
            if *cam_playing {
                cam_playing.set(false);
            } else {
                if *cam_total_s > 0.0 && *cam_time_s >= *cam_total_s - 1e-3 {
                    seek_cam_to.emit((0.0, true));
                }
                cam_playing.set(true);
            }
        })
    };

    let on_cam_reset = {
        let cam_playing = cam_playing.clone();
        let seek_cam_to = seek_cam_to.clone();
        Callback::from(move |_| {
            cam_playing.set(false);
            seek_cam_to.emit((0.0, true));
        })
    };

    let on_cam_final = {
        let cam_playing = cam_playing.clone();
        let cam_total_s = cam_total_s.clone();
        let seek_cam_to = seek_cam_to.clone();
        Callback::from(move |_| {
            cam_playing.set(false);
            seek_cam_to.emit((*cam_total_s, true));
        })
    };

    let on_cam_scrub = {
        let cam_playing = cam_playing.clone();
        let cam_total_s = cam_total_s.clone();
        let seek_cam_to = seek_cam_to.clone();
        Callback::from(move |e: InputEvent| {
            if let Some(inp) = e.target_dyn_into::<HtmlInputElement>()
                && let Ok(v) = inp.value().parse::<f64>()
            {
                cam_playing.set(false);
                let target_t = (v / 1000.0).clamp(0.0, 1.0) * *cam_total_s;
                seek_cam_to.emit((target_t, false));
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
    let in_cam = *view_mode == ViewMode::Cam;
    let combined_diags: Vec<Diagnostic> = {
        let mut v = (*diagnostics).clone();
        if in_cam || !cam_diags.is_empty() {
            v.extend(cam_diags.iter().cloned());
        }
        v
    };
    let error_count = combined_diags
        .iter()
        .filter(|d| d.severity == "error")
        .count();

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
                        ref={slot_select_ref}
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
                    <div class="mode-switch" title="Switch between CAD B-rep modeling and CAM subtractive simulation">
                        <button
                            class={classes!("mode-btn", (!in_cam).then_some("active"))}
                            onclick={{
                                let vm = view_mode.clone();
                                Callback::from(move |_| vm.set(ViewMode::Cad))
                            }}
                        >
                            {"CAD"}
                        </button>
                        <button
                            class={classes!("mode-btn", in_cam.then_some("active"), (*has_cam).then_some("has-cam"))}
                            onclick={{
                                let vm = view_mode.clone();
                                Callback::from(move |_| vm.set(ViewMode::Cam))
                            }}
                        >
                            <span>{"CAM"}</span>
                            { if *has_cam && *cam_op_count > 0 {
                                html! {
                                    <span class="mode-pill">
                                        { if cam_setups.len() > 1 {
                                            format!("{}s", cam_setups.len())
                                        } else {
                                            format!("{}", *cam_op_count)
                                        }}
                                    </span>
                                }
                            } else {
                                html! {}
                            }}
                        </button>
                    </div>

                    <button
                        class={classes!("btn", (*show_tools_modal).then_some("btn-active"))}
                        onclick={{
                            let stm = show_tools_modal.clone();
                            let tie = tool_import_err.clone();
                            Callback::from(move |_| {
                                tie.set(String::new());
                                stm.set(true);
                            })
                        }}
                        title="Edit reusable central Tool Library (reference in scripts via tool(1) or tool(\"name\"))"
                    >
                        {format!("Tools ({})", tool_library.len())}
                    </button>

                    { if *is_building || *cam_building {
                        html! {
                            <span class="status-pill busy">
                                <span class="spinner-dot" />
                                <span>{ if *cam_building { "Planning CAM…" } else { "Building…" } }</span>
                                <button class="cancel-btn" onclick={on_cancel_click.clone()} title="Cancel current build">{"✕"}</button>
                            </span>
                        }
                    } else if in_cam {
                        html! {
                            <span class={classes!("status-pill", if *cam_ok { "ok" } else { "err" })}>
                                { if *cam_ok {
                                    format!("✓ CAM {:.0} ms", *cam_build_ms)
                                } else {
                                    format!("✕ {} error", error_count.max(1))
                                }}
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

                    { if in_cam {
                        html! {
                            <>
                                <select
                                    ref={post_select_ref}
                                    class="select"
                                    value={(*cam_post).clone()}
                                    onchange={on_post_change.clone()}
                                    title="CNC controller post-processor dialect"
                                >
                                    { for POST_OPTIONS.iter().map(|(id, label)| {
                                        html! {
                                            <option value={*id} selected={*cam_post == *id}>{*label}</option>
                                        }
                                    }) }
                                </select>
                                <button
                                    class="btn btn-primary"
                                    onclick={on_export_gcode.clone()}
                                    disabled={cam_gcode.is_empty()}
                                    title="Download generated CNC G-code"
                                >
                                    {"⬇ G-code"}
                                </button>
                            </>
                        }
                    } else {
                        html! {
                            <>
                                <button class="btn" onclick={on_export_step} title="Export exact B-rep STEP AP214">
                                    {"⬇ STEP"}
                                </button>
                                <button class="btn" onclick={on_export_stl} title="Export triangle mesh STL">
                                    {"⬇ STL"}
                                </button>
                            </>
                        }
                    }}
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
                                <span class={classes!("tab-count", (!combined_diags.is_empty()).then_some("err"))}>
                                    {combined_diags.len()}
                                </span>
                            </button>
                            <button
                                class={classes!("tab-btn", (*active_tab == BottomTab::Faces).then_some("active"))}
                                onclick={{ let t = active_tab.clone(); Callback::from(move |_| t.set(BottomTab::Faces)) }}
                            >
                                {"Face Names"}
                                <span class="tab-count">{face_names.len()}</span>
                            </button>
                            { if *has_cam || in_cam || !cam_gcode.is_empty() {
                                html! {
                                    <button
                                        class={classes!("tab-btn", (*active_tab == BottomTab::Gcode).then_some("active"))}
                                        onclick={{ let t = active_tab.clone(); Callback::from(move |_| t.set(BottomTab::Gcode)) }}
                                    >
                                        {"G-code"}
                                        <span class="tab-count">{cam_stats.gcode_lines}</span>
                                    </button>
                                }
                            } else {
                                html! {}
                            }}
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
                                    if combined_diags.is_empty() {
                                        html! { <div class="empty-hint">{"No errors — exact B-rep solid & CAM checks are clean."}</div> }
                                    } else {
                                        html! {
                                            <>
                                                { for combined_diags.iter().map(|d| {
                                                    let line = d.line;
                                                    let is_warn = d.severity != "error";
                                                    html! {
                                                        <div
                                                            class={classes!("diag-item", is_warn.then_some("diag-warn"))}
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
                                BottomTab::Gcode => {
                                    if cam_gcode.is_empty() {
                                        html! {
                                            <div class="empty-hint">
                                                {"Switch to "}
                                                <strong>{"CAM"}</strong>
                                                {" mode in the top bar to generate toolpaths and G-code."}
                                            </div>
                                        }
                                    } else {
                                        const MAX_PREVIEW_LINES: usize = 1200;
                                        let total_lines = cam_gcode.lines().count();
                                        let preview = if total_lines > MAX_PREVIEW_LINES {
                                            let head: Vec<&str> =
                                                cam_gcode.lines().take(MAX_PREVIEW_LINES).collect();
                                            format!(
                                                "{}\n; ... {} more lines (click Download .nc for complete program)",
                                                head.join("\n"),
                                                total_lines - MAX_PREVIEW_LINES
                                            )
                                        } else {
                                            (*cam_gcode).clone()
                                        };
                                        html! {
                                            <div class="gcode-pane">
                                                <div class="gcode-bar">
                                                    <span class="gcode-meta">
                                                        {format!(
                                                            "{} · {} lines · est. {} · {:.0} mm³ removed",
                                                            cam_post.to_uppercase(),
                                                            total_lines,
                                                            format_mmss(cam_stats.total_time_s),
                                                            cam_stats.removed_volume
                                                        )}
                                                    </span>
                                                    <div class="gcode-actions">
                                                        <button class="vp-btn" onclick={on_copy_gcode.clone()}>
                                                            { if *cam_copied { "✓ Copied" } else { "Copy" } }
                                                        </button>
                                                        <button class="vp-btn active" onclick={on_export_gcode.clone()}>
                                                            {"⬇ Download"}
                                                        </button>
                                                    </div>
                                                </div>
                                                <pre class="gcode-pre">{preview}</pre>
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
                        let label = if *cam_building {
                            "Generating toolpaths & simulating stock…"
                        } else {
                            "Building geometry…"
                        };
                        html! {
                            <>
                                <div class="vp-progress-track">
                                    <div class="vp-progress-bar" />
                                </div>
                                <div class="vp-loading-pill">
                                    <span class="vp-spinner" />
                                    <span>{label}</span>
                                    <span class="vp-elapsed">{format!("{secs:.1}s")}</span>
                                    <button class="vp-cancel" onclick={on_cancel_click.clone()}>{"Cancel"}</button>
                                </div>
                            </>
                        }
                    } else {
                        html! {}
                    }}

                    { if in_cam && cam_setups.len() > 1 {
                        let on_setup_change = {
                            let on_sel = on_select_setup.clone();
                            Callback::from(move |e: Event| {
                                if let Some(sel) = e.target_dyn_into::<HtmlSelectElement>()
                                    && let Ok(idx) = sel.value().parse::<usize>()
                                {
                                    on_sel.emit(idx);
                                }
                            })
                        };
                        html! {
                            <div class="cam-setup-bar" title="Switch between CAM setups defined in this script">
                                <span class="cam-setup-label">{"Setup"}</span>
                                <select
                                    ref={setup_select_ref}
                                    class="select cam-setup-select"
                                    value={active_cam_setup.to_string()}
                                    onchange={on_setup_change}
                                >
                                    { for cam_setups.iter().map(|s| {
                                        let idx = s.index;
                                        html! {
                                            <option value={idx.to_string()} selected={idx == *active_cam_setup}>
                                                {format!("S{}: {} ({} ops)", idx + 1, s.name, s.op_count)}
                                            </option>
                                        }
                                    }) }
                                </select>
                            </div>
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
                        { if in_cam {
                            html! {
                                <>
                                    <button
                                        class={classes!("vp-btn", (*cam_show_stock).then_some("active"))}
                                        onclick={{ let s = cam_show_stock.clone(); Callback::from(move |_| s.set(!*s)) }}
                                        title="Toggle machined billet stock mesh"
                                    >{"Stock"}</button>
                                    <button
                                        class={classes!("vp-btn", (*cam_show_ghost).then_some("active"))}
                                        onclick={{ let s = cam_show_ghost.clone(); Callback::from(move |_| s.set(!*s)) }}
                                        title="Toggle translucent CAD target part overlay"
                                    >{"Ghost"}</button>
                                    <button
                                        class={classes!("vp-btn", (*cam_show_toolpath).then_some("active"))}
                                        onclick={{ let s = cam_show_toolpath.clone(); Callback::from(move |_| s.set(!*s)) }}
                                        title="Toggle color-coded CL-data toolpath backplot"
                                    >{"Paths"}</button>
                                    <button
                                        class={classes!("vp-btn", (*cam_show_cutter).then_some("active"))}
                                        onclick={{ let s = cam_show_cutter.clone(); Callback::from(move |_| s.set(!*s)) }}
                                        title="Toggle 3D cutting tool model"
                                    >{"Tool"}</button>
                                    <button
                                        class={classes!("vp-btn", (*show_grid).then_some("active"))}
                                        onclick={{ let s = show_grid.clone(); Callback::from(move |_| s.set(!*s)) }}
                                    >{"Grid"}</button>
                                </>
                            }
                        } else {
                            html! {
                                <>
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
                                </>
                            }
                        }}
                    </div>

                    { if !in_cam && *clip_enabled {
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

                    { if in_cam && !*cam_building && !*has_cam && cam_stats.segment_count == 0 {
                        let load_cam_ex = {
                            let ls = load_slot.clone();
                            Callback::from(move |_| {
                                if let Some(ex) = EXAMPLES.iter().find(|e| e.id == "cam_adaptive_housing") {
                                    ls.emit((example_slot_id(ex.id), ex.code.to_string()));
                                }
                            })
                        };
                        html! {
                            <div class="cam-empty-card">
                                <div class="cam-empty-title">{"No CAM job in this script yet"}</div>
                                <p class="cam-empty-desc">
                                    {"Add "}
                                    <code>{"let job = cam_job(part, #{ stock_margin: 4.0 });"}</code>
                                    {", attach operations like "}
                                    <code>{"job.pocket(...)"}</code>
                                    {" / "}
                                    <code>{"job.profile(...)"}</code>
                                    {", and call "}
                                    <code>{"show_cam(job);"}</code>
                                    {"."}
                                </p>
                                <button class="btn btn-primary" onclick={load_cam_ex}>
                                    {"Load [CAM] Adaptive Island Housing Example"}
                                </button>
                            </div>
                        }
                    } else {
                        html! {}
                    }}

                    { if in_cam && *cam_total_s > 0.0 {
                        let frac = (*cam_time_s / *cam_total_s).clamp(0.0, 1.0);
                        let slider_val = (frac * 1000.0).round() as i32;
                        let xyz = *cam_tool_xyz;
                        let clean_sim = cam_stats.collision_count == 0 && cam_stats.gouge_count == 0;
                        html! {
                            <div class="cam-player-bar">
                                <div class="cam-player-top">
                                    <div class="cam-player-controls">
                                        <button class="vp-btn" onclick={on_cam_reset.clone()} title="Reset to uncut billet">{"⏮"}</button>
                                        <button
                                            class={classes!("vp-btn", "cam-play-btn", (*cam_playing).then_some("active"))}
                                            onclick={on_cam_play_toggle.clone()}
                                            title="Play / Pause subtractive stock simulation"
                                        >
                                            { if *cam_playing { "⏸ Pause" } else { "▶ Simulate" } }
                                        </button>
                                        <button class="vp-btn" onclick={on_cam_final.clone()} title="Jump to finished machined part">{"⏭"}</button>
                                    </div>
                                    <div class="cam-speed-group" title="Simulation playback speed">
                                        { for [1.0, 10.0, 50.0, 200.0].into_iter().map(|spd| {
                                            let active = (*cam_speed - spd).abs() < 0.1;
                                            let cs = cam_speed.clone();
                                            html! {
                                                <button
                                                    class={classes!("axis-btn", active.then_some("active"))}
                                                    onclick={Callback::from(move |_| cs.set(spd))}
                                                >
                                                    {format!("{spd:.0}×")}
                                                </button>
                                            }
                                        }) }
                                    </div>
                                    <span class="cam-time-readout">
                                        {format!("{} / {}", format_mmss(*cam_time_s), format_mmss(*cam_total_s))}
                                    </span>
                                    <span class={classes!("cam-verify-pill", if clean_sim { "ok" } else { "warn" })}>
                                        { if clean_sim {
                                            "✓ 0 Collisions · 0 Gouges".to_string()
                                        } else {
                                            format!("⚠ {} coll · {} gouge", cam_stats.collision_count, cam_stats.gouge_count)
                                        }}
                                    </span>
                                </div>
                                <input
                                    class="cam-scrubber"
                                    type="range"
                                    min="0"
                                    max="1000"
                                    value={slider_val.to_string()}
                                    oninput={on_cam_scrub.clone()}
                                />
                                <div class="cam-player-meta">
                                    <span class="cam-op-tag">{(*cam_active_op).clone()}</span>
                                    <span class="cam-tool-tag">{format!("T{}", *cam_active_tool)}</span>
                                    <span class="cam-xyz-tag">
                                        {format!("X {:6.2}  Y {:6.2}  Z {:6.2}", xyz[0], xyz[1], xyz[2])}
                                    </span>
                                    <span class="cam-legend">
                                        <i class="dot cut" />{"Cut"}
                                        <i class="dot rapid" />{"Rapid"}
                                        <i class="dot plunge" />{"Plunge"}
                                        <i class="dot lead" />{"Lead"}
                                    </span>
                                </div>
                            </div>
                        }
                    } else {
                        html! {}
                    }}

                    { if !in_cam && !hovered_face.is_empty() {
                        html! {
                            <div class="hud-face">
                                <span>{format!("face: {}", *hovered_face)}</span>
                                <span class="muted">{"click to insert"}</span>
                            </div>
                        }
                    } else {
                        html! {}
                    }}

                    { if in_cam {
                        html! {
                            <div class="hud-stats hud-stats-cam">
                                <div>{"Ops:     "}<strong>{format!("{} ops · {} tools", cam_stats.op_count, cam_stats.tool_count)}</strong></div>
                                <div>{"Removed: "}<strong>{format!("{:.0} mm³", cam_stats.removed_volume)}</strong></div>
                                <div>{"Moves:   "}<strong>{format!("{} segs · {} lines", cam_stats.segment_count, cam_stats.gcode_lines)}</strong></div>
                            </div>
                        }
                    } else {
                        html! {
                            <div class="hud-stats">
                                <div>{"Volume: "}<strong>{format!("{:.2} mm³", stats.total_volume)}</strong></div>
                                <div>{"Area:   "}<strong>{format!("{:.2} mm²", stats.total_area)}</strong></div>
                                <div>{"Size:   "}<strong>{format!("{sx:.1} × {sy:.1} × {sz:.1} mm")}</strong></div>
                                <div>{"B-rep:  "}<strong>{format!("{} faces · {} edges · {} tris", stats.total_faces, stats.total_edges, stats.total_triangles)}</strong></div>
                            </div>
                        }
                    }}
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

            { if *show_tools_modal {
                let idx = (*selected_tool_idx).min(tool_library.len().saturating_sub(1));
                let cur_tool = tool_library.get(idx).cloned();
                let update_field = {
                    let tl = tool_library.clone();
                    move |f: Box<dyn Fn(&mut ToolLibraryEntry)>| {
                        let mut list = (*tl).clone();
                        if let Some(item) = list.get_mut(idx) {
                            f(item);
                            tl.set(list);
                        }
                    }
                };
                html! {
                    <div
                        class="modal-backdrop"
                        onclick={on_close_tools_modal.clone()}
                    >
                        <div
                            class="modal-card modal-tools"
                            onclick={Callback::from(|e: MouseEvent| e.stop_propagation())}
                        >
                            <div class="modal-header">
                                <span>{"Central Tool Library"}</span>
                                <button class="modal-close" onclick={on_close_tools_modal.clone()}>{"✕"}</button>
                            </div>

                            <div class="tools-layout">
                                <div class="tools-sidebar">
                                    <div class="tools-list">
                                        { for tool_library.iter().enumerate().map(|(i, t)| {
                                            let active = i == idx;
                                            let sti = selected_tool_idx.clone();
                                            html! {
                                                <button
                                                    class={classes!("tool-row", active.then_some("active"))}
                                                    onclick={Callback::from(move |_| sti.set(i))}
                                                >
                                                    <span class="tool-num">{format!("T{}", t.number)}</span>
                                                    <span class="tool-info">
                                                        <span class="tool-name">{&t.name}</span>
                                                        <span class="tool-sub">
                                                            {format!("⌀{:.2} · {}", t.diameter, t.kind_display())}
                                                        </span>
                                                    </span>
                                                </button>
                                            }
                                        }) }
                                    </div>
                                    <div class="tools-sidebar-actions">
                                        <button class="btn btn-primary" onclick={on_add_tool.clone()}>{"+ Add"}</button>
                                        <button class="btn" onclick={on_import_tools.clone()} title="Import tool library JSON">{"Import"}</button>
                                        <button class="btn" onclick={on_export_tools.clone()} title="Export tool library JSON">{"Export"}</button>
                                        <button class="btn" onclick={on_reset_tools.clone()} title="Restore default starter tools">{"Reset"}</button>
                                    </div>
                                </div>

                                <div class="tools-editor">
                                    { if !tool_import_err.is_empty() {
                                        html! { <div class="diag-item">{(*tool_import_err).clone()}</div> }
                                    } else { html! {} } }

                                    { if let Some(t) = cur_tool {
                                        let kind_str = t.kind.clone();
                                        let is_bull = kind_str == "bull_mill";
                                        let is_angled = matches!(kind_str.as_str(), "drill" | "chamfer_mill" | "v_bit");
                                        let is_chamfer = kind_str == "chamfer_mill";
                                        let is_vbit = kind_str == "v_bit";
                                        let tnum = t.number;
                                        let tname = t.name.clone();
                                        html! {
                                            <>
                                                <div class="tool-snippet-bar">
                                                    <span>
                                                        {"Use in script: "}
                                                        <code>{format!("tool({tnum})")}</code>
                                                        {" or "}
                                                        <code>{format!("tool(\"{tname}\")")}</code>
                                                    </span>
                                                    <button
                                                        class="vp-btn active"
                                                        onclick={Callback::from(move |_| bridge::insert_at_cursor(&format!("tool({tnum})")))}
                                                    >
                                                        {"Insert"}
                                                    </button>
                                                </div>

                                                <div class="tools-form-grid">
                                                    <label class="tool-field">
                                                        <span>{"Tool # (T)"}</span>
                                                        <input
                                                            class="modal-input"
                                                            type="number"
                                                            min="1"
                                                            step="1"
                                                            value={t.number.to_string()}
                                                            onchange={{
                                                                let uf = update_field.clone();
                                                                Callback::from(move |e: Event| {
                                                                    if let Some(inp) = e.target_dyn_into::<HtmlInputElement>()
                                                                        && let Ok(v) = inp.value().parse::<u32>()
                                                                        && v > 0
                                                                    {
                                                                        uf(Box::new(move |item| item.number = v));
                                                                    }
                                                                })
                                                            }}
                                                        />
                                                    </label>

                                                    <label class="tool-field tool-field-wide">
                                                        <span>{"Name"}</span>
                                                        <input
                                                            class="modal-input"
                                                            type="text"
                                                            value={t.name.clone()}
                                                            oninput={{
                                                                let uf = update_field.clone();
                                                                Callback::from(move |e: InputEvent| {
                                                                    if let Some(inp) = e.target_dyn_into::<HtmlInputElement>() {
                                                                        let val = inp.value();
                                                                        uf(Box::new(move |item| item.name = val.clone()));
                                                                    }
                                                                })
                                                            }}
                                                        />
                                                    </label>

                                                    <label class="tool-field tool-field-wide">
                                                        <span>{"Geometry Type"}</span>
                                                        <select
                                                            ref={tool_kind_select_ref}
                                                            class="modal-input"
                                                            value={t.kind.clone()}
                                                            onchange={{
                                                                let uf = update_field.clone();
                                                                Callback::from(move |e: Event| {
                                                                    if let Some(sel) = e.target_dyn_into::<HtmlSelectElement>() {
                                                                        let val = sel.value();
                                                                        uf(Box::new(move |item| {
                                                                            item.kind = val.clone();
                                                                            if val == "drill" && item.angle_deg <= 90.0 {
                                                                                item.angle_deg = 118.0;
                                                                            } else if val == "chamfer_mill" {
                                                                                item.angle_deg = 90.0;
                                                                            } else if val == "v_bit" {
                                                                                item.angle_deg = 60.0;
                                                                            } else if val == "bull_mill" && item.corner_radius <= 0.0 {
                                                                                item.corner_radius = (item.diameter * 0.15).max(0.5);
                                                                            }
                                                                        }));
                                                                    }
                                                                })
                                                            }}
                                                        >
                                                            { for TOOL_KIND_OPTIONS.iter().map(|(id, lbl)| {
                                                                html! {
                                                                    <option value={*id} selected={t.kind == *id}>{*lbl}</option>
                                                                }
                                                            }) }
                                                        </select>
                                                    </label>

                                                    <label class="tool-field">
                                                        <span>{"Diameter (mm)"}</span>
                                                        <input
                                                            class="modal-input"
                                                            type="number"
                                                            step="0.1"
                                                            min="0.1"
                                                            value={format!("{:.3}", t.diameter).trim_end_matches('0').trim_end_matches('.').to_string()}
                                                            onchange={{
                                                                let uf = update_field.clone();
                                                                Callback::from(move |e: Event| {
                                                                    if let Some(inp) = e.target_dyn_into::<HtmlInputElement>()
                                                                        && let Ok(v) = inp.value().parse::<f64>()
                                                                        && v > 0.0
                                                                    {
                                                                        uf(Box::new(move |item| {
                                                                            item.diameter = v;
                                                                            item.shank_diameter = v;
                                                                        }));
                                                                    }
                                                                })
                                                            }}
                                                        />
                                                    </label>

                                                    <label class="tool-field">
                                                        <span>{"Flute Len (mm)"}</span>
                                                        <input
                                                            class="modal-input"
                                                            type="number"
                                                            step="0.5"
                                                            min="1"
                                                            value={format!("{:.2}", t.flute_length).trim_end_matches('0').trim_end_matches('.').to_string()}
                                                            onchange={{
                                                                let uf = update_field.clone();
                                                                Callback::from(move |e: Event| {
                                                                    if let Some(inp) = e.target_dyn_into::<HtmlInputElement>()
                                                                        && let Ok(v) = inp.value().parse::<f64>()
                                                                        && v > 0.0
                                                                    {
                                                                        uf(Box::new(move |item| item.flute_length = v));
                                                                    }
                                                                })
                                                            }}
                                                        />
                                                    </label>

                                                    <label class="tool-field">
                                                        <span>{"Stickout Len (mm)"}</span>
                                                        <input
                                                            class="modal-input"
                                                            type="number"
                                                            step="1"
                                                            min="5"
                                                            value={format!("{:.2}", t.length).trim_end_matches('0').trim_end_matches('.').to_string()}
                                                            onchange={{
                                                                let uf = update_field.clone();
                                                                Callback::from(move |e: Event| {
                                                                    if let Some(inp) = e.target_dyn_into::<HtmlInputElement>()
                                                                        && let Ok(v) = inp.value().parse::<f64>()
                                                                        && v > 0.0
                                                                    {
                                                                        uf(Box::new(move |item| item.length = v));
                                                                    }
                                                                })
                                                            }}
                                                        />
                                                    </label>

                                                    <label class="tool-field">
                                                        <span>{"Flutes"}</span>
                                                        <input
                                                            class="modal-input"
                                                            type="number"
                                                            step="1"
                                                            min="1"
                                                            value={t.flutes.to_string()}
                                                            onchange={{
                                                                let uf = update_field.clone();
                                                                Callback::from(move |e: Event| {
                                                                    if let Some(inp) = e.target_dyn_into::<HtmlInputElement>()
                                                                        && let Ok(v) = inp.value().parse::<u32>()
                                                                        && v > 0
                                                                    {
                                                                        uf(Box::new(move |item| item.flutes = v));
                                                                    }
                                                                })
                                                            }}
                                                        />
                                                    </label>

                                                    { if is_bull {
                                                        html! {
                                                            <label class="tool-field">
                                                                <span>{"Corner Radius (mm)"}</span>
                                                                <input
                                                                    class="modal-input"
                                                                    type="number"
                                                                    step="0.1"
                                                                    min="0.05"
                                                                    value={format!("{:.2}", t.corner_radius)}
                                                                    onchange={{
                                                                        let uf = update_field.clone();
                                                                        Callback::from(move |e: Event| {
                                                                            if let Some(inp) = e.target_dyn_into::<HtmlInputElement>()
                                                                                && let Ok(v) = inp.value().parse::<f64>()
                                                                            {
                                                                                uf(Box::new(move |item| item.corner_radius = v.max(0.0)));
                                                                            }
                                                                        })
                                                                    }}
                                                                />
                                                            </label>
                                                        }
                                                    } else { html! {} } }

                                                    { if is_angled {
                                                        html! {
                                                            <label class="tool-field">
                                                                <span>{"Included Angle (°)"}</span>
                                                                <input
                                                                    class="modal-input"
                                                                    type="number"
                                                                    step="1"
                                                                    min="15"
                                                                    max="170"
                                                                    value={format!("{:.1}", t.angle_deg)}
                                                                    onchange={{
                                                                        let uf = update_field.clone();
                                                                        Callback::from(move |e: Event| {
                                                                            if let Some(inp) = e.target_dyn_into::<HtmlInputElement>()
                                                                                && let Ok(v) = inp.value().parse::<f64>()
                                                                            {
                                                                                uf(Box::new(move |item| item.angle_deg = v.clamp(10.0, 175.0)));
                                                                            }
                                                                        })
                                                                    }}
                                                                />
                                                            </label>
                                                        }
                                                    } else { html! {} } }

                                                    { if is_chamfer {
                                                        html! {
                                                            <label class="tool-field">
                                                                <span>{"Flat Tip ⌀ (mm)"}</span>
                                                                <input
                                                                    class="modal-input"
                                                                    type="number"
                                                                    step="0.1"
                                                                    min="0"
                                                                    value={format!("{:.2}", t.tip_diameter)}
                                                                    onchange={{
                                                                        let uf = update_field.clone();
                                                                        Callback::from(move |e: Event| {
                                                                            if let Some(inp) = e.target_dyn_into::<HtmlInputElement>()
                                                                                && let Ok(v) = inp.value().parse::<f64>()
                                                                            {
                                                                                uf(Box::new(move |item| item.tip_diameter = v.max(0.0)));
                                                                            }
                                                                        })
                                                                    }}
                                                                />
                                                            </label>
                                                        }
                                                    } else { html! {} } }

                                                    { if is_vbit {
                                                        html! {
                                                            <label class="tool-field">
                                                                <span>{"Tip Radius (mm)"}</span>
                                                                <input
                                                                    class="modal-input"
                                                                    type="number"
                                                                    step="0.05"
                                                                    min="0"
                                                                    value={format!("{:.2}", t.tip_radius)}
                                                                    onchange={{
                                                                        let uf = update_field.clone();
                                                                        Callback::from(move |e: Event| {
                                                                            if let Some(inp) = e.target_dyn_into::<HtmlInputElement>()
                                                                                && let Ok(v) = inp.value().parse::<f64>()
                                                                            {
                                                                                uf(Box::new(move |item| item.tip_radius = v.max(0.0)));
                                                                            }
                                                                        })
                                                                    }}
                                                                />
                                                            </label>
                                                        }
                                                    } else { html! {} } }

                                                    <label class="tool-field">
                                                        <span>{"Spindle (RPM)"}</span>
                                                        <input
                                                            class="modal-input"
                                                            type="number"
                                                            step="500"
                                                            min="100"
                                                            value={format!("{:.0}", t.nominal_rpm)}
                                                            onchange={{
                                                                let uf = update_field.clone();
                                                                Callback::from(move |e: Event| {
                                                                    if let Some(inp) = e.target_dyn_into::<HtmlInputElement>()
                                                                        && let Ok(v) = inp.value().parse::<f64>()
                                                                    {
                                                                        uf(Box::new(move |item| item.nominal_rpm = v.max(0.0)));
                                                                    }
                                                                })
                                                            }}
                                                        />
                                                    </label>

                                                    <label class="tool-field">
                                                        <span>{"Feed (mm/min)"}</span>
                                                        <input
                                                            class="modal-input"
                                                            type="number"
                                                            step="25"
                                                            min="10"
                                                            value={format!("{:.0}", t.nominal_feed)}
                                                            onchange={{
                                                                let uf = update_field.clone();
                                                                Callback::from(move |e: Event| {
                                                                    if let Some(inp) = e.target_dyn_into::<HtmlInputElement>()
                                                                        && let Ok(v) = inp.value().parse::<f64>()
                                                                    {
                                                                        uf(Box::new(move |item| item.nominal_feed = v.max(1.0)));
                                                                    }
                                                                })
                                                            }}
                                                        />
                                                    </label>

                                                    <label class="tool-field">
                                                        <span>{"Plunge (mm/min)"}</span>
                                                        <input
                                                            class="modal-input"
                                                            type="number"
                                                            step="10"
                                                            min="10"
                                                            value={format!("{:.0}", t.nominal_plunge_feed)}
                                                            onchange={{
                                                                let uf = update_field.clone();
                                                                Callback::from(move |e: Event| {
                                                                    if let Some(inp) = e.target_dyn_into::<HtmlInputElement>()
                                                                        && let Ok(v) = inp.value().parse::<f64>()
                                                                    {
                                                                        uf(Box::new(move |item| item.nominal_plunge_feed = v.max(1.0)));
                                                                    }
                                                                })
                                                            }}
                                                        />
                                                    </label>
                                                </div>

                                                <div class="modal-actions">
                                                    <div class="modal-actions-left">
                                                        <button
                                                            type="button"
                                                            class="btn btn-danger"
                                                            disabled={tool_library.len() <= 1}
                                                            onclick={on_delete_tool.clone()}
                                                        >
                                                            {"Delete Tool"}
                                                        </button>
                                                    </div>
                                                    <div class="modal-actions-right">
                                                        <button
                                                            type="button"
                                                            class="btn btn-primary"
                                                            onclick={on_close_tools_modal.clone()}
                                                        >
                                                            {"Apply & Close"}
                                                        </button>
                                                    </div>
                                                </div>
                                            </>
                                        }
                                    } else { html! {} } }
                                </div>
                            </div>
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

use std::cell::RefCell;

use cad_core::{
    CamCachedPost, ToolLibraryEntry, evaluate_cam_setup, evaluate_with_tools, export_step,
    export_stl, parse_post_kind, post_kind_id, tess::PartMesh,
};
use js_sys::{Array, Float32Array, Object, Reflect, Uint8Array, Uint32Array};
use wasm_bindgen::{JsCast, JsValue, closure::Closure};
use web_sys::{DedicatedWorkerGlobalScope, MessageEvent};

thread_local! {
    static CACHED_CAM: RefCell<Option<CamCachedPost>> = const { RefCell::new(None) };
}

fn set_prop(obj: &Object, key: &str, val: &JsValue) {
    let _ = Reflect::set(obj, &JsValue::from_str(key), val);
}

fn get_str(obj: &JsValue, key: &str) -> String {
    Reflect::get(obj, &JsValue::from_str(key))
        .ok()
        .and_then(|v| v.as_string())
        .unwrap_or_default()
}

fn get_f64(obj: &JsValue, key: &str, default: f64) -> f64 {
    Reflect::get(obj, &JsValue::from_str(key))
        .ok()
        .and_then(|v| v.as_f64())
        .unwrap_or(default)
}

fn get_bool(obj: &JsValue, key: &str) -> bool {
    Reflect::get(obj, &JsValue::from_str(key))
        .ok()
        .and_then(|v| v.as_bool())
        .unwrap_or(false)
}

fn parse_tools_json(raw: &str) -> Option<Vec<ToolLibraryEntry>> {
    if raw.trim().is_empty() {
        return None;
    }
    serde_json::from_str::<Vec<ToolLibraryEntry>>(raw).ok()
}

fn worker_now_ms(scope: &DedicatedWorkerGlobalScope) -> f64 {
    scope.performance().map(|p| p.now()).unwrap_or(0.0)
}

/// Pack a `PartMesh` using flat TypedArrays and register their ArrayBuffers for zero-copy transfer.
fn pack_part_mesh(part: &PartMesh, transfers: &Array) -> Object {
    let obj = Object::new();
    set_prop(&obj, "name", &JsValue::from_str(&part.name));
    set_prop(&obj, "color", &JsValue::from_str(&part.color));

    let pos = Float32Array::from(part.positions.as_slice());
    let nrm = Float32Array::from(part.normals.as_slice());
    let idx = Uint32Array::from(part.indices.as_slice());
    let edges = Float32Array::from(part.edge_positions.as_slice());
    let tri_face = Uint32Array::from(part.tri_face_idx.as_slice());

    transfers.push(&pos.buffer());
    transfers.push(&nrm.buffer());
    transfers.push(&idx.buffer());
    transfers.push(&edges.buffer());
    transfers.push(&tri_face.buffer());

    set_prop(&obj, "positions", &pos);
    set_prop(&obj, "normals", &nrm);
    set_prop(&obj, "indices", &idx);
    set_prop(&obj, "edge_positions", &edges);
    set_prop(&obj, "tri_face_idx", &tri_face);

    let labels = Array::new();
    for lbl in &part.face_labels {
        labels.push(&JsValue::from_str(lbl));
    }
    set_prop(&obj, "face_labels", &labels);

    obj
}

fn handle_message(scope: &DedicatedWorkerGlobalScope, data: JsValue) {
    let kind = get_str(&data, "kind");
    let id = get_f64(&data, "id", 0.0);

    match kind.as_str() {
        "eval" => {
            let script = get_str(&data, "script");
            let quality = get_f64(&data, "quality", 1.0);
            let auto_fit = get_bool(&data, "autoFit");
            let tools = parse_tools_json(&get_str(&data, "toolsJson"));

            let t0 = worker_now_ms(scope);
            let res = evaluate_with_tools(&script, quality, tools);
            let eval_ms = worker_now_ms(scope) - t0;

            let resp = Object::new();
            let transfers = Array::new();

            set_prop(&resp, "kind", &JsValue::from_str("evalResult"));
            set_prop(&resp, "id", &JsValue::from_f64(id));
            set_prop(&resp, "ok", &JsValue::from_bool(res.ok));
            set_prop(&resp, "autoFit", &JsValue::from_bool(auto_fit));
            set_prop(&resp, "evalMs", &JsValue::from_f64(eval_ms));
            set_prop(&resp, "hasCam", &JsValue::from_bool(res.has_cam));
            set_prop(
                &resp,
                "camOpCount",
                &JsValue::from_f64(res.cam_op_count as f64),
            );
            set_prop(
                &resp,
                "camDefaultPost",
                &JsValue::from_str(&res.cam_default_post),
            );

            let setups_json =
                serde_json::to_string(&res.cam_setups).unwrap_or_else(|_| "[]".into());
            set_prop(&resp, "camSetupsJson", &JsValue::from_str(&setups_json));

            let parts_arr = Array::new();
            for part in &res.parts {
                parts_arr.push(&pack_part_mesh(part, &transfers));
            }
            set_prop(&resp, "parts", &parts_arr);

            let diags_json =
                serde_json::to_string(&res.diagnostics).unwrap_or_else(|_| "[]".into());
            let logs_json = serde_json::to_string(&res.logs).unwrap_or_else(|_| "[]".into());
            let faces_json = serde_json::to_string(&res.face_names).unwrap_or_else(|_| "[]".into());
            let stats_json = serde_json::to_string(&res.stats).unwrap_or_else(|_| "{}".into());

            set_prop(&resp, "diagnosticsJson", &JsValue::from_str(&diags_json));
            set_prop(&resp, "logsJson", &JsValue::from_str(&logs_json));
            set_prop(&resp, "faceNamesJson", &JsValue::from_str(&faces_json));
            set_prop(&resp, "statsJson", &JsValue::from_str(&stats_json));

            let _ = scope.post_message_with_transfer(&resp, &transfers);
        }
        "build_cam" => {
            let script = get_str(&data, "script");
            let setup_index = get_f64(&data, "setupIndex", 0.0).max(0.0) as usize;
            let post_str = get_str(&data, "post");
            let post_opt = if post_str.trim().is_empty() {
                None
            } else {
                Some(post_str.as_str())
            };
            let tools = parse_tools_json(&get_str(&data, "toolsJson"));

            let t0 = worker_now_ms(scope);
            let out = evaluate_cam_setup(&script, setup_index, post_opt, tools);
            let build_ms = worker_now_ms(scope) - t0;

            CACHED_CAM.with(|c| {
                *c.borrow_mut() = out.cached_program.clone();
            });

            let resp = Object::new();
            let transfers = Array::new();

            set_prop(&resp, "kind", &JsValue::from_str("camResult"));
            set_prop(&resp, "id", &JsValue::from_f64(id));
            set_prop(&resp, "ok", &JsValue::from_bool(out.ok));
            set_prop(&resp, "buildMs", &JsValue::from_f64(build_ms));
            set_prop(
                &resp,
                "setupIndex",
                &JsValue::from_f64(out.setup_index as f64),
            );
            set_prop(&resp, "setupName", &JsValue::from_str(&out.setup_name));
            set_prop(
                &resp,
                "postKind",
                &JsValue::from_str(post_kind_id(out.post_kind)),
            );
            set_prop(&resp, "gcode", &JsValue::from_str(&out.gcode));

            let bp_pos = Float32Array::from(out.backplot_positions.as_slice());
            let bp_kinds = Uint8Array::from(out.backplot_kinds.as_slice());
            let st_pos = Float32Array::from(out.final_stock.positions.as_slice());
            let st_nrm = Float32Array::from(out.final_stock.normals.as_slice());
            let st_idx = Uint32Array::from(out.final_stock.indices.as_slice());

            transfers.push(&bp_pos.buffer());
            transfers.push(&bp_kinds.buffer());
            transfers.push(&st_pos.buffer());
            transfers.push(&st_nrm.buffer());
            transfers.push(&st_idx.buffer());

            set_prop(&resp, "backplotPositions", &bp_pos);
            set_prop(&resp, "backplotKinds", &bp_kinds);
            set_prop(&resp, "stockPositions", &st_pos);
            set_prop(&resp, "stockNormals", &st_nrm);
            set_prop(&resp, "stockIndices", &st_idx);

            if let Some(ref gm) = out.ghost_mesh {
                let ghost_obj = pack_part_mesh(gm, &transfers);
                set_prop(&resp, "ghostMesh", &ghost_obj);
            }

            let diags_json =
                serde_json::to_string(&out.diagnostics).unwrap_or_else(|_| "[]".into());
            let stats_json = serde_json::to_string(&out.stats).unwrap_or_else(|_| "{}".into());
            let timeline_json =
                serde_json::to_string(&out.timeline).unwrap_or_else(|_| "{}".into());
            let setups_json = serde_json::to_string(&out.setups).unwrap_or_else(|_| "[]".into());

            set_prop(&resp, "diagnosticsJson", &JsValue::from_str(&diags_json));
            set_prop(&resp, "statsJson", &JsValue::from_str(&stats_json));
            set_prop(&resp, "timelineJson", &JsValue::from_str(&timeline_json));
            set_prop(&resp, "setupsJson", &JsValue::from_str(&setups_json));

            let _ = scope.post_message_with_transfer(&resp, &transfers);
        }
        "repost_cam" => {
            let post_str = get_str(&data, "post");
            let resp = Object::new();
            set_prop(&resp, "kind", &JsValue::from_str("repostResult"));
            set_prop(&resp, "id", &JsValue::from_f64(id));

            let result = match parse_post_kind(&post_str) {
                Ok(pk) => CACHED_CAM.with(|c| match c.borrow().as_ref() {
                    Some(cached) => cached.post(pk).map(|gc| (post_kind_id(pk), gc)),
                    None => Err("no CAM toolpath cached yet".into()),
                }),
                Err(e) => Err(e.to_string()),
            };

            match result {
                Ok((pk_id, gcode)) => {
                    set_prop(&resp, "ok", &JsValue::from_bool(true));
                    set_prop(&resp, "postKind", &JsValue::from_str(pk_id));
                    set_prop(&resp, "gcode", &JsValue::from_str(&gcode));
                }
                Err(err) => {
                    set_prop(&resp, "ok", &JsValue::from_bool(false));
                    set_prop(&resp, "postKind", &JsValue::from_str(&post_str));
                    set_prop(&resp, "error", &JsValue::from_str(&err));
                }
            }
            let _ = scope.post_message(&resp);
        }
        "export_step" => {
            let script = get_str(&data, "script");
            let filename = get_str(&data, "filename");
            let resp = Object::new();
            set_prop(&resp, "kind", &JsValue::from_str("exportResult"));
            set_prop(&resp, "id", &JsValue::from_f64(id));
            set_prop(&resp, "filename", &JsValue::from_str(&filename));
            set_prop(&resp, "mime", &JsValue::from_str("application/step"));
            match export_step(&script) {
                Ok(content) => {
                    set_prop(&resp, "ok", &JsValue::from_bool(true));
                    set_prop(&resp, "content", &JsValue::from_str(&content));
                }
                Err(err) => {
                    set_prop(&resp, "ok", &JsValue::from_bool(false));
                    set_prop(&resp, "error", &JsValue::from_str(&err));
                }
            }
            let _ = scope.post_message(&resp);
        }
        "export_stl" => {
            let script = get_str(&data, "script");
            let quality = get_f64(&data, "quality", 1.0);
            let filename = get_str(&data, "filename");
            let resp = Object::new();
            set_prop(&resp, "kind", &JsValue::from_str("exportResult"));
            set_prop(&resp, "id", &JsValue::from_f64(id));
            set_prop(&resp, "filename", &JsValue::from_str(&filename));
            set_prop(&resp, "mime", &JsValue::from_str("model/stl"));
            match export_stl(&script, quality) {
                Ok(content) => {
                    set_prop(&resp, "ok", &JsValue::from_bool(true));
                    set_prop(&resp, "content", &JsValue::from_str(&content));
                }
                Err(err) => {
                    set_prop(&resp, "ok", &JsValue::from_bool(false));
                    set_prop(&resp, "error", &JsValue::from_str(&err));
                }
            }
            let _ = scope.post_message(&resp);
        }
        _ => {}
    }
}

fn main() {
    console_error_panic_hook::set_once();

    let scope: DedicatedWorkerGlobalScope = js_sys::global()
        .dyn_into()
        .expect("cad-worker must run inside a DedicatedWorkerGlobalScope");

    let scope_clone = scope.clone();
    let onmessage = Closure::<dyn FnMut(MessageEvent)>::new(move |ev: MessageEvent| {
        handle_message(&scope_clone, ev.data());
    });
    scope.set_onmessage(Some(onmessage.as_ref().unchecked_ref()));
    onmessage.forget();

    // Signal main thread that WASM worker is initialized and ready
    let ready = Object::new();
    set_prop(&ready, "kind", &JsValue::from_str("ready"));
    let _ = scope.post_message(&ready);
}

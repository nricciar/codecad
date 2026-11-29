use cad_core::{evaluate, export_step, export_stl, tess::PartMesh};
use js_sys::{Array, Float32Array, Object, Reflect, Uint32Array};
use wasm_bindgen::{JsCast, JsValue, closure::Closure};
use web_sys::{DedicatedWorkerGlobalScope, MessageEvent};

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

fn worker_now_ms(scope: &DedicatedWorkerGlobalScope) -> f64 {
    scope
        .performance()
        .map(|p| p.now())
        .unwrap_or(0.0)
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

            let t0 = worker_now_ms(scope);
            let res = evaluate(&script, quality);
            let eval_ms = worker_now_ms(scope) - t0;

            let resp = Object::new();
            let transfers = Array::new();

            set_prop(&resp, "kind", &JsValue::from_str("evalResult"));
            set_prop(&resp, "id", &JsValue::from_f64(id));
            set_prop(&resp, "ok", &JsValue::from_bool(res.ok));
            set_prop(&resp, "autoFit", &JsValue::from_bool(auto_fit));
            set_prop(&resp, "evalMs", &JsValue::from_f64(eval_ms));

            let parts_arr = Array::new();
            for part in &res.parts {
                parts_arr.push(&pack_part_mesh(part, &transfers));
            }
            set_prop(&resp, "parts", &parts_arr);

            let diags_json =
                serde_json::to_string(&res.diagnostics).unwrap_or_else(|_| "[]".into());
            let logs_json = serde_json::to_string(&res.logs).unwrap_or_else(|_| "[]".into());
            let faces_json =
                serde_json::to_string(&res.face_names).unwrap_or_else(|_| "[]".into());
            let stats_json = serde_json::to_string(&res.stats).unwrap_or_else(|_| "{}".into());

            set_prop(&resp, "diagnosticsJson", &JsValue::from_str(&diags_json));
            set_prop(&resp, "logsJson", &JsValue::from_str(&logs_json));
            set_prop(&resp, "faceNamesJson", &JsValue::from_str(&faces_json));
            set_prop(&resp, "statsJson", &JsValue::from_str(&stats_json));

            let _ = scope.post_message_with_transfer(&resp, &transfers);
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

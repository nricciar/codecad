use js_sys::{Float32Array, Uint32Array};
use wasm_bindgen::{JsCast, JsValue, prelude::*};
use web_sys::{Blob, BlobPropertyBag, HtmlAnchorElement, Url};

#[wasm_bindgen]
extern "C" {
    #[wasm_bindgen(js_namespace = ["window", "CodeCadBridge"], js_name = initWorker)]
    pub fn init_worker(
        on_busy: &Closure<dyn FnMut(bool)>,
        on_eval_done: &Closure<dyn FnMut(bool, f64, String, String, String, String, String)>,
        on_export_done: &Closure<dyn FnMut(bool, String, String, String, String)>,
    );

    #[wasm_bindgen(js_namespace = ["window", "CodeCadBridge"], js_name = setCamCallbacks)]
    pub fn set_cam_callbacks(
        on_cam_busy: &Closure<dyn FnMut(bool)>,
        on_cam_done: &Closure<dyn FnMut(bool, f64, String, String, String, String, String)>,
        on_repost_done: &Closure<dyn FnMut(bool, String, String, String)>,
    );

    #[wasm_bindgen(js_namespace = ["window", "CodeCadBridge"], js_name = setToolLibraryJson)]
    pub fn set_tool_library_json(json: &str);

    #[wasm_bindgen(js_namespace = ["window", "CodeCadBridge"], js_name = requestEval)]
    pub fn request_eval(script: &str, quality: f64, auto_fit: bool);

    #[wasm_bindgen(js_namespace = ["window", "CodeCadBridge"], js_name = requestBuildCam)]
    pub fn request_build_cam(script: &str, setup_index: usize, post: &str);

    #[wasm_bindgen(js_namespace = ["window", "CodeCadBridge"], js_name = requestRepostCam)]
    pub fn request_repost_cam(post: &str);

    #[wasm_bindgen(js_namespace = ["window", "CodeCadBridge"], js_name = cancelEval)]
    pub fn cancel_eval();

    #[wasm_bindgen(js_namespace = ["window", "CodeCadBridge"], js_name = requestExportStep)]
    pub fn request_export_step(script: &str, filename: &str);

    #[wasm_bindgen(js_namespace = ["window", "CodeCadBridge"], js_name = requestExportStl)]
    pub fn request_export_stl(script: &str, quality: f64, filename: &str);

    #[wasm_bindgen(js_namespace = ["window", "CodeCadBridge"], js_name = mountEditor)]
    pub fn mount_editor(
        container: &web_sys::Element,
        initial_code: &str,
        api_docs_json: &str,
        on_change: &Closure<dyn FnMut(String)>,
        on_run: &Closure<dyn FnMut()>,
        on_save: &Closure<dyn FnMut()>,
    );

    #[wasm_bindgen(js_namespace = ["window", "CodeCadBridge"], js_name = focusEditor)]
    pub fn focus_editor();

    #[wasm_bindgen(js_namespace = ["window", "CodeCadBridge"], js_name = openTextFile)]
    pub fn open_text_file(on_loaded: &Closure<dyn FnMut(String, String)>);

    #[wasm_bindgen(js_namespace = ["window", "CodeCadBridge"], js_name = setEditorCode)]
    pub fn set_editor_code(code: &str);

    #[wasm_bindgen(js_namespace = ["window", "CodeCadBridge"], js_name = setEditorDiagnostics)]
    pub fn set_editor_diagnostics(diags_json: &str);

    #[wasm_bindgen(js_namespace = ["window", "CodeCadBridge"], js_name = insertAtCursor)]
    pub fn insert_at_cursor(text: &str);

    #[wasm_bindgen(js_namespace = ["window", "CodeCadBridge"], js_name = jumpToLine)]
    pub fn jump_to_line(line: usize);

    #[wasm_bindgen(js_namespace = ["window", "CodeCadBridge"], js_name = mountViewport)]
    pub fn mount_viewport(
        container: &web_sys::Element,
        on_face_hover: &Closure<dyn FnMut(String)>,
        on_face_click: &Closure<dyn FnMut(String)>,
    );

    #[wasm_bindgen(js_namespace = ["window", "CodeCadBridge"], js_name = clearScene)]
    pub fn clear_scene();

    #[wasm_bindgen(js_namespace = ["window", "CodeCadBridge"], js_name = highlightFaceName)]
    pub fn highlight_face_name(name: &str);

    #[wasm_bindgen(js_namespace = ["window", "CodeCadBridge"], js_name = setClipPlane)]
    pub fn set_clip_plane(enabled: bool, axis: &str, t: f64, flip: bool);

    #[wasm_bindgen(js_namespace = ["window", "CodeCadBridge"], js_name = setCameraView)]
    pub fn set_camera_view(mode: &str);

    #[wasm_bindgen(js_namespace = ["window", "CodeCadBridge"], js_name = setViewportOptions)]
    pub fn set_viewport_options(edges: bool, xray: bool, wireframe: bool, grid: bool);

    #[wasm_bindgen(js_namespace = ["window", "CodeCadBridge"], js_name = setViewportMode)]
    pub fn set_viewport_mode(mode: &str);

    #[wasm_bindgen(js_namespace = ["window", "CodeCadBridge"], js_name = setCamOptions)]
    pub fn set_cam_options(
        show_stock: bool,
        show_ghost: bool,
        show_toolpath: bool,
        show_cutter: bool,
        show_grid: bool,
    );

    #[wasm_bindgen(js_namespace = ["window", "CodeCadBridge"], js_name = clearCamScene)]
    pub fn clear_cam_scene();

    #[wasm_bindgen(js_namespace = ["window", "CodeCadBridge"], js_name = updateCamStockMesh)]
    pub fn update_cam_stock_mesh(
        positions: &Float32Array,
        normals: &Float32Array,
        indices: &Uint32Array,
    );

    #[wasm_bindgen(js_namespace = ["window", "CodeCadBridge"], js_name = setCamCutterState)]
    pub fn set_cam_cutter_state(x: f32, y: f32, z: f32, tool_json: &str);

    #[wasm_bindgen(js_namespace = ["window", "CodeCadBridge"], js_name = copyText)]
    pub fn copy_text(text: &str);
}

pub fn is_bridge_ready() -> bool {
    let Some(win) = web_sys::window() else {
        return false;
    };
    js_sys::Reflect::get(&win, &JsValue::from_str("CodeCadBridge"))
        .map(|v| !v.is_undefined() && !v.is_null())
        .unwrap_or(false)
}

pub fn download_text_file(filename: &str, content: &str, mime: &str) {
    let Some(win) = web_sys::window() else { return };
    let Some(doc) = win.document() else { return };

    let parts = js_sys::Array::of1(&JsValue::from_str(content));
    let bag = BlobPropertyBag::new();
    bag.set_type(mime);

    let Ok(blob) = Blob::new_with_str_sequence_and_options(&parts, &bag) else {
        return;
    };
    let Ok(url) = Url::create_object_url_with_blob(&blob) else {
        return;
    };
    if let Ok(el) = doc.create_element("a")
        && let Ok(a) = el.dyn_into::<HtmlAnchorElement>()
    {
        a.set_href(&url);
        a.set_download(filename);
        a.click();
    }
    let _ = Url::revoke_object_url(&url);
}

pub mod bindings;
pub mod cam;
pub mod cam_geom;
pub mod doc;
pub mod examples;
pub mod params;
pub mod tess;
pub mod tool_lib;
pub mod types;

pub use cam::{
    CamBuildOutput, CamCachedPost, CamOpSummary, CamSetupInfo, CamSimPlayer, CamStats,
    CamTimelinePayload, CamToolViz, SimFrameState, SimSegment, StockMeshBuf, parse_post_kind,
    post_kind_id,
};
pub use doc::{
    disambiguate_names, next_unique_name, parse_script_name, sanitize_filename_stem,
    set_script_name,
};
pub use params::{ScriptParam, parse_params, update_param_in_script};
pub use tool_lib::{ToolLibraryEntry, default_tool_library};

use std::{cell::RefCell, collections::BTreeSet, rc::Rc};

use rhai::{Array, Dynamic, EvalAltResult, Position, Scope};
use serde::{Deserialize, Serialize};

use crate::{
    bindings::{DEFAULT_PALETTE, build_engine},
    cam::{CadCamJob, compile_cam_job},
    tess::{PartMesh, export_step_items, export_stl_parts, tessellate_item},
    types::{CadSolid, SceneItem},
};

#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct Diagnostic {
    pub line: usize,
    pub col: usize,
    pub severity: String,
    pub message: String,
}

#[derive(Clone, Debug, Default, Serialize, Deserialize)]
pub struct ModelStats {
    pub part_count: usize,
    pub total_volume: f64,
    pub total_area: f64,
    pub total_faces: usize,
    pub total_edges: usize,
    pub total_triangles: usize,
    pub bbox_min: [f64; 3],
    pub bbox_max: [f64; 3],
}

#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct EvalResult {
    pub ok: bool,
    pub parts: Vec<PartMesh>,
    pub diagnostics: Vec<Diagnostic>,
    pub logs: Vec<String>,
    pub face_names: Vec<String>,
    pub stats: ModelStats,
    pub has_cam: bool,
    pub cam_op_count: usize,
    pub cam_default_post: String,
    pub cam_setups: Vec<CamSetupInfo>,
}

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct ApiDocEntry {
    pub name: String,
    pub kind: String,
    /// Receiver CAD type if this is a method (e.g. `"Solid"`, `"Profile"`, `"Sketch"`, `"Frame"`).
    pub receiver: Option<String>,
    /// Cleaned return CAD type (e.g. `"Solid"`, `"Profile"`, `"f64"`).
    pub returns: String,
    /// Parameter names (excluding `self` receiver for methods), used for snippet completion.
    pub param_names: Vec<String>,
    pub signature: String,
    pub doc: String,
}

fn pos_to_line_col(pos: Position) -> (usize, usize) {
    let line = pos.line().unwrap_or(1);
    let col = pos.position().unwrap_or(1);
    (line, col)
}

fn extract_eval_diagnostic(err: &EvalAltResult) -> Diagnostic {
    let (line, col) = pos_to_line_col(err.position());
    let message = match err {
        EvalAltResult::ErrorRuntime(val, _) => val.to_string(),
        other => other.to_string(),
    };
    Diagnostic {
        line,
        col,
        severity: "error".into(),
        message,
    }
}

fn run_script_full(
    script: &str,
    tool_library: Option<Vec<ToolLibraryEntry>>,
) -> Result<(Vec<SceneItem>, Vec<CadCamJob>, Vec<String>), (Diagnostic, Vec<String>)> {
    let scene = Rc::new(RefCell::new(Vec::<SceneItem>::new()));
    let logs = Rc::new(RefCell::new(Vec::<String>::new()));
    let cam_out = Rc::new(RefCell::new(Vec::<CadCamJob>::new()));
    let lib_rc = tool_library.map(Rc::new);

    let engine = build_engine(
        Some(scene.clone()),
        Some(logs.clone()),
        Some(cam_out.clone()),
        lib_rc,
    );

    let ast = match engine.compile(script) {
        Ok(ast) => ast,
        Err(parse_err) => {
            let (line, col) = pos_to_line_col(parse_err.position());
            return Err((
                Diagnostic {
                    line,
                    col,
                    severity: "error".into(),
                    message: parse_err.to_string(),
                },
                logs.borrow().clone(),
            ));
        }
    };

    let mut scope = Scope::new();
    let result: Dynamic = match engine.eval_ast_with_scope(&mut scope, &ast) {
        Ok(v) => v,
        Err(err) => {
            return Err((extract_eval_diagnostic(&err), logs.borrow().clone()));
        }
    };

    let mut items = scene.borrow().clone();
    let mut cam_jobs = cam_out.borrow().clone();

    // If the user returned a CamJob (or [CamJob, ...]) directly without calling `show_cam(...)`, capture it.
    if cam_jobs.is_empty() {
        if let Some(job) = result.clone().try_cast::<CadCamJob>() {
            cam_jobs.push(job);
        } else if let Some(arr) = result.clone().try_cast::<Array>() {
            for elem in arr {
                if let Some(job) = elem.try_cast::<CadCamJob>() {
                    cam_jobs.push(job);
                }
            }
        }
    }

    // If the user didn't call `show(...)`, collect the final returned Solid, [Solid, ...],
    // or fall back to the first CamJob's target solid.
    if items.is_empty() {
        if let Some(solid) = result.clone().try_cast::<CadSolid>() {
            items.push(SceneItem {
                name: "part_1".into(),
                color: DEFAULT_PALETTE[0].into(),
                solid,
            });
        } else if let Some(arr) = result.try_cast::<Array>() {
            for (idx, elem) in arr.into_iter().enumerate() {
                if let Some(solid) = elem.try_cast::<CadSolid>() {
                    items.push(SceneItem {
                        name: format!("part_{}", idx + 1),
                        color: DEFAULT_PALETTE[idx % DEFAULT_PALETTE.len()].into(),
                        solid,
                    });
                }
            }
        } else if let Some(first_job) = cam_jobs.first() {
            items.push(SceneItem {
                name: "part_1".into(),
                color: DEFAULT_PALETTE[0].into(),
                solid: first_job.solid.clone(),
            });
        }
    }

    Ok((items, cam_jobs, logs.borrow().clone()))
}

fn run_script_to_items(
    script: &str,
) -> Result<(Vec<SceneItem>, Vec<String>), (Diagnostic, Vec<String>)> {
    let (items, _, logs) = run_script_full(script, None)?;
    Ok((items, logs))
}

/// Fast syntax-only validation (no geometry evaluation).
pub fn check_syntax(script: &str) -> Vec<Diagnostic> {
    let engine = build_engine(None, None, None, None);
    match engine.compile(script) {
        Ok(_) => Vec::new(),
        Err(parse_err) => {
            let (line, col) = pos_to_line_col(parse_err.position());
            vec![Diagnostic {
                line,
                col,
                severity: "error".into(),
                message: parse_err.to_string(),
            }]
        }
    }
}

/// Evaluate a Rhai CAD script using the default tool library.
pub fn evaluate(script: &str, quality: f64) -> EvalResult {
    evaluate_with_tools(script, quality, None)
}

/// Evaluate a Rhai CAD script with a custom tool library, build exact B-rep solids via `springrep`,
/// and tessellate for 3D display. Heavy CAM toolpath/sim computation is skipped here.
pub fn evaluate_with_tools(
    script: &str,
    quality: f64,
    tool_library: Option<Vec<ToolLibraryEntry>>,
) -> EvalResult {
    let (items, cam_jobs, logs) = match run_script_full(script, tool_library) {
        Ok(triple) => triple,
        Err((diag, logs)) => {
            return EvalResult {
                ok: false,
                parts: Vec::new(),
                diagnostics: vec![diag],
                logs,
                face_names: Vec::new(),
                stats: ModelStats::default(),
                has_cam: false,
                cam_op_count: 0,
                cam_default_post: "grbl".into(),
                cam_setups: Vec::new(),
            };
        }
    };

    let cam_setups: Vec<CamSetupInfo> = cam_jobs
        .iter()
        .enumerate()
        .map(|(idx, j)| CamSetupInfo {
            index: idx,
            name: j.name.clone(),
            op_count: j.operations.len(),
            default_post: post_kind_id(j.default_post).to_string(),
        })
        .collect();
    let has_cam = !cam_setups.is_empty();
    let cam_op_count: usize = cam_setups.iter().map(|s| s.op_count).sum();
    let cam_default_post = cam_setups
        .first()
        .map(|s| s.default_post.clone())
        .unwrap_or_else(|| "grbl".into());

    let mut parts = Vec::with_capacity(items.len());
    let mut all_face_names = BTreeSet::new();
    let mut stats = ModelStats {
        part_count: items.len(),
        bbox_min: [f64::INFINITY; 3],
        bbox_max: [f64::NEG_INFINITY; 3],
        ..Default::default()
    };

    for item in &items {
        match tessellate_item(item, quality, &mut all_face_names) {
            Ok(pm) => {
                stats.total_volume += pm.volume;
                stats.total_area += pm.area;
                stats.total_faces += pm.face_count;
                stats.total_edges += pm.edge_count;
                stats.total_triangles += pm.indices.len() / 3;
                for k in 0..3 {
                    stats.bbox_min[k] = stats.bbox_min[k].min(pm.bbox_min[k]);
                    stats.bbox_max[k] = stats.bbox_max[k].max(pm.bbox_max[k]);
                }
                parts.push(pm);
            }
            Err(msg) => {
                return EvalResult {
                    ok: false,
                    parts: Vec::new(),
                    diagnostics: vec![Diagnostic {
                        line: 1,
                        col: 1,
                        severity: "error".into(),
                        message: msg,
                    }],
                    logs,
                    face_names: Vec::new(),
                    stats: ModelStats::default(),
                    has_cam,
                    cam_op_count,
                    cam_default_post,
                    cam_setups,
                };
            }
        }
    }

    if parts.is_empty() {
        stats.bbox_min = [0.0; 3];
        stats.bbox_max = [0.0; 3];
    }

    EvalResult {
        ok: true,
        parts,
        diagnostics: Vec::new(),
        logs,
        face_names: all_face_names.into_iter().collect(),
        stats,
        has_cam,
        cam_op_count,
        cam_default_post,
        cam_setups,
    }
}

fn empty_cam_error(diag: Diagnostic, post_kind: cam_post::PostKind) -> CamBuildOutput {
    CamBuildOutput {
        ok: false,
        diagnostics: vec![diag],
        setup_index: 0,
        setup_name: String::new(),
        setups: Vec::new(),
        post_kind,
        gcode: String::new(),
        backplot_positions: Vec::new(),
        backplot_kinds: Vec::new(),
        final_stock: StockMeshBuf::default(),
        ghost_mesh: None,
        timeline: CamTimelinePayload {
            stock_min_cad: [0.0; 3],
            stock_max_cad: [0.0; 3],
            stock_top_z: 0.0,
            sim_resolution: 0.5,
            tools: Vec::new(),
            ops: Vec::new(),
            segments: Vec::new(),
        },
        stats: CamStats::default(),
        cached_program: None,
    }
}

/// Evaluate setup 0 of a script's CAM job using the default tool library.
pub fn evaluate_cam(script: &str, post_override: Option<&str>) -> CamBuildOutput {
    evaluate_cam_setup(script, 0, post_override, None)
}

/// Evaluate a specific setup (`setup_index`) of a script's `show_cam(job)` pipeline with a custom tool library.
pub fn evaluate_cam_setup(
    script: &str,
    setup_index: usize,
    post_override: Option<&str>,
    tool_library: Option<Vec<ToolLibraryEntry>>,
) -> CamBuildOutput {
    let post_kind = match post_override {
        Some(s) if !s.trim().is_empty() => match parse_post_kind(s) {
            Ok(pk) => Some(pk),
            Err(e) => {
                return empty_cam_error(
                    Diagnostic {
                        line: 1,
                        col: 1,
                        severity: "error".into(),
                        message: e.to_string(),
                    },
                    cam_post::PostKind::Grbl,
                );
            }
        },
        _ => None,
    };

    let cam_jobs = match run_script_full(script, tool_library) {
        Ok((_, jobs, _)) if !jobs.is_empty() => jobs,
        Ok((_, _, _)) => {
            return empty_cam_error(
                Diagnostic {
                    line: 1,
                    col: 1,
                    severity: "warning".into(),
                    message: "No CAM job defined in this script. Add `let job = cam_job(part, #{ ... }); ... show_cam(job);` to generate toolpaths.".into(),
                },
                post_kind.unwrap_or(cam_post::PostKind::Grbl),
            );
        }
        Err((diag, _)) => {
            return empty_cam_error(diag, post_kind.unwrap_or(cam_post::PostKind::Grbl));
        }
    };

    let setups: Vec<CamSetupInfo> = cam_jobs
        .iter()
        .enumerate()
        .map(|(idx, j)| CamSetupInfo {
            index: idx,
            name: j.name.clone(),
            op_count: j.operations.len(),
            default_post: post_kind_id(j.default_post).to_string(),
        })
        .collect();

    let idx = setup_index.min(cam_jobs.len() - 1);
    let mut out = compile_cam_job(&cam_jobs[idx], post_kind);
    out.setup_index = idx;
    out.setup_name = cam_jobs[idx].name.clone();
    out.setups = setups;
    out
}

/// Evaluate a script and export exact B-rep STEP AP214 text.
pub fn export_step(script: &str) -> Result<String, String> {
    let (items, _) = run_script_to_items(script).map_err(|(d, _)| d.message)?;
    export_step_items(&items)
}

/// Evaluate a script and export ASCII STL text.
pub fn export_stl(script: &str, quality: f64) -> Result<String, String> {
    let res = evaluate(script, quality);
    if !res.ok {
        let msg = res
            .diagnostics
            .first()
            .map(|d| d.message.clone())
            .unwrap_or_else(|| "evaluation failed".into());
        return Err(msg);
    }
    if res.parts.is_empty() {
        return Err("no solids to export".into());
    }
    Ok(export_stl_parts(&res.parts))
}

/// Generate autocomplete & hover documentation entries directly from Rhai's registered engine metadata.
pub fn api_docs() -> Vec<ApiDocEntry> {
    let engine = build_engine(None, None, None, None);
    let raw_json = engine
        .gen_fn_metadata_to_json(false)
        .unwrap_or_else(|_| "{}".into());

    let mut entries = Vec::new();
    let mut seen = BTreeSet::new();

    if let Ok(val) = serde_json::from_str::<serde_json::Value>(&raw_json)
        && let Some(fns) = val.get("functions").and_then(|v| v.as_array())
    {
        for f in fns {
            let name = f.get("name").and_then(|v| v.as_str()).unwrap_or("");
            if name.is_empty()
                || name.starts_with("get$")
                || name.starts_with("set$")
                || matches!(
                    name,
                    "+" | "-" | "*" | "/" | "&" | "show" | "show_named" | "show_cam" | "tool"
                )
            {
                continue;
            }
            let parsed_params: Vec<(String, String)> = f
                .get("params")
                .and_then(|v| v.as_array())
                .map(|arr| {
                    arr.iter()
                        .map(|p| {
                            let pn = p.get("name").and_then(|s| s.as_str()).unwrap_or("_");
                            let pt = p.get("type").and_then(|s| s.as_str()).unwrap_or("any");
                            (pn.to_string(), friendly_param_type(pn, pt))
                        })
                        .collect()
                })
                .unwrap_or_default();

            let ret = f
                .get("returnType")
                .and_then(|v| v.as_str())
                .map(clean_type_name)
                .unwrap_or_else(|| "()".into());

            // Methods take `Solid`, `Profile`, `Sketch`, `Frame` (as `&mut`) as their first parameter.
            // Note: free functions like `section(profile, frame)` or `diff_all(target, tools)`
            // take owned values; check the raw type for `&mut` or known method names.
            let first_raw_type = f
                .get("params")
                .and_then(|v| v.as_array())
                .and_then(|a| a.first())
                .and_then(|p| p.get("type"))
                .and_then(|s| s.as_str())
                .unwrap_or("");

            let receiver = if first_raw_type.starts_with("&mut ") {
                parsed_params.first().map(|(_, ty)| ty.clone())
            } else {
                None
            };

            let is_method = receiver.is_some();

            let param_names: Vec<String> = if is_method {
                parsed_params
                    .iter()
                    .skip(1)
                    .map(|(n, _)| n.clone())
                    .collect()
            } else {
                parsed_params.iter().map(|(n, _)| n.clone()).collect()
            };

            let sig = if let Some(ref recv) = receiver {
                let rest: Vec<String> = parsed_params
                    .iter()
                    .skip(1)
                    .map(|(n, t)| format!("{n}: {t}"))
                    .collect();
                format!("{recv}.{name}({}) -> {ret}", rest.join(", "))
            } else {
                let all: Vec<String> = parsed_params
                    .iter()
                    .map(|(n, t)| format!("{n}: {t}"))
                    .collect();
                format!("{name}({}) -> {ret}", all.join(", "))
            };

            let doc = f
                .get("docComments")
                .and_then(|v| v.as_array())
                .map(|arr| {
                    arr.iter()
                        .filter_map(|s| s.as_str())
                        .map(|s| s.trim_start_matches("///").trim())
                        .collect::<Vec<_>>()
                        .join(" ")
                })
                .unwrap_or_default();

            if seen.insert((name.to_string(), sig.clone())) {
                entries.push(ApiDocEntry {
                    name: name.to_string(),
                    kind: if is_method { "method" } else { "function" }.into(),
                    receiver,
                    returns: ret,
                    param_names,
                    signature: sig,
                    doc,
                });
            }
        }
    }

    // Add closure-registered scene/logging helpers with explicit docs
    for (name, pnames, sig, doc) in [
        (
            "show",
            vec!["solid"],
            "show(solid: Solid, color?: string)",
            "Add a solid to the 3D scene (with optional hex color like \"#4b8ec8\").",
        ),
        (
            "show_named",
            vec!["solid", "name", "color"],
            "show_named(solid: Solid, name: string, color: string)",
            "Add a named, colored solid to the 3D scene and STEP assembly.",
        ),
        (
            "show_cam",
            vec!["job"],
            "show_cam(job: CamJob)",
            "Register a CAM setup for 2.5D toolpath generation, subtractive stock simulation, and G-code export. Call multiple times for multi-setup / multi-part jobs!",
        ),
        (
            "tool",
            vec!["id_or_name", "opts"],
            "tool(id_or_name: int | string, opts?: map) -> CamTool",
            "Look up a reusable tool from the central Tool Library by number (e.g. tool(1)) or name (e.g. tool(\"6mm Flat\")), with optional feed/rpm/flute_len overrides.",
        ),
        (
            "print",
            vec!["message"],
            "print(message: any)",
            "Log a message or measurement into the output console.",
        ),
    ] {
        entries.push(ApiDocEntry {
            name: name.into(),
            kind: "function".into(),
            receiver: None,
            returns: "()".into(),
            param_names: pnames.into_iter().map(String::from).collect(),
            signature: sig.into(),
            doc: doc.into(),
        });
    }

    entries.sort_by(|a, b| a.name.cmp(&b.name).then(a.signature.cmp(&b.signature)));
    entries
}

fn friendly_param_type(param_name: &str, raw_type: &str) -> String {
    let cleaned = clean_type_name(raw_type);
    if cleaned != "num" {
        return cleaned;
    }
    match param_name {
        "pairs" => "edge_pairs".into(),
        "faces" | "open_faces" => "face_names".into(),
        "target" | "target_or_opts" => "face_or_profile".into(),
        "origin" | "axis" | "dir" | "normal" | "z_dir" | "x_hint" | "apex" => "vec3".into(),
        _ => cleaned,
    }
}

fn clean_type_name(raw: &str) -> String {
    let mut s = raw.trim();
    // Unwrap RhaiResult<T> or Result<T, E>
    if let Some(inner) = s
        .strip_prefix("RhaiResult<")
        .and_then(|x| x.strip_suffix('>'))
    {
        s = inner.trim();
    } else if let Some(inner) = s.strip_prefix("Result<").and_then(|x| x.strip_suffix('>')) {
        s = inner.split(',').next().unwrap_or(inner).trim();
    }
    s = s.trim_start_matches("&mut ").trim_start_matches('&').trim();
    let short = s.rsplit("::").next().unwrap_or(s);
    match short {
        "CadSolid" | "Solid" => "Solid".into(),
        "CadProfile" | "Profile" => "Profile".into(),
        "CadSketch" | "Sketch" => "Sketch".into(),
        "CadFrame" | "Frame" => "Frame".into(),
        "CadVec2" | "Vec2" => "Vec2".into(),
        "CadVec3" | "Vec3" => "Vec3".into(),
        "CadLeg" | "Leg" => "Leg".into(),
        "CadSection" | "Section" => "Section".into(),
        "CadCamTool" | "CamTool" => "CamTool".into(),
        "CadCamJob" | "CamJob" => "CamJob".into(),
        "Dynamic" => "num".into(),
        "ImmutableString" | "str" | "String" => "string".into(),
        "Array" => "array".into(),
        "Map" => "map".into(),
        "i64" | "INT" => "int".into(),
        "f64" | "FLOAT" => "float".into(),
        other => other.into(),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::examples::EXAMPLES;

    #[test]
    fn all_builtin_examples_build_cleanly() {
        for ex in EXAMPLES {
            let t0 = std::time::Instant::now();
            let res = evaluate(ex.code, 1.0);
            println!(
                "example '{}': ok={} parts={} vol={:.1} tris={} ({:.0}ms)",
                ex.id,
                res.ok,
                res.parts.len(),
                res.stats.total_volume,
                res.stats.total_triangles,
                t0.elapsed().as_secs_f64() * 1000.0
            );
            assert!(res.ok, "example '{}' failed: {:?}", ex.id, res.diagnostics);
            assert!(
                !res.parts.is_empty(),
                "example '{}' produced no parts",
                ex.id
            );
            assert!(
                res.stats.total_volume > 1.0,
                "example '{}' had tiny/zero volume: {}",
                ex.id,
                res.stats.total_volume
            );
            assert!(
                res.stats.total_triangles > 10,
                "example '{}' produced too few triangles",
                ex.id
            );
            let step = export_step(ex.code).expect("STEP export should succeed");
            assert!(step.contains("ISO-10303-21;"));
        }
    }

    #[test]
    fn syntax_and_geometry_errors_report_line_numbers() {
        let bad_syntax = "let x = 10;\nlet y = ;\n";
        let diags = check_syntax(bad_syntax);
        assert_eq!(diags.len(), 1);
        assert_eq!(diags[0].line, 2);

        let bad_geom = "let p = rect(20, 20).extrude(10, \"p\");\np.fillet([\"nope.a\", \"nope.b\"], 2.0, \"f\")";
        let res = evaluate(bad_geom, 1.0);
        assert!(!res.ok);
        assert_eq!(res.diagnostics[0].line, 2);
    }

    #[test]
    fn metadata_contains_documented_cad_functions() {
        let docs = api_docs();
        for d in &docs {
            println!(
                "{:8} recv={:?} ret={}  {}",
                d.kind, d.receiver, d.returns, d.signature
            );
        }
        assert!(
            docs.iter()
                .any(|d| d.name == "cylinder" && d.kind == "function" && d.returns == "Solid")
        );
        assert!(docs.iter().any(|d| d.name == "translate"
            && d.receiver.as_deref() == Some("Solid")
            && d.returns == "Solid"));
        assert!(docs.iter().any(|d| d.name == "translate"
            && d.receiver.as_deref() == Some("Frame")
            && d.returns == "Frame"));
        assert!(docs.iter().any(|d| d.name == "extrude"
            && d.receiver.as_deref() == Some("Profile")
            && d.returns == "Solid"));
        assert!(docs.iter().any(|d| d.name == "fillet"
            && d.receiver.as_deref() == Some("Solid")
            && !d.doc.is_empty()));
        assert!(docs.iter().any(|d| d.name == "line_to"
            && d.receiver.as_deref() == Some("Sketch")
            && d.returns == "Sketch"));
        assert!(
            docs.iter()
                .any(|d| d.name == "shell" && d.receiver.as_deref() == Some("Solid"))
        );
        assert!(
            docs.iter()
                .any(|d| d.name == "loft" && d.kind == "function" && d.returns == "Solid")
        );
        assert!(
            docs.iter()
                .any(|d| d.name == "cam_job" && d.returns == "CamJob")
        );
        assert!(
            docs.iter()
                .any(|d| d.name == "pocket" && d.receiver.as_deref() == Some("CamJob"))
        );
        assert!(docs.iter().any(|d| d.name == "show_cam"));
        assert!(docs.iter().any(|d| d.name == "tool"));
    }

    #[test]
    fn all_cam_examples_plan_simulate_and_post_cleanly() {
        let cam_examples: Vec<_> = EXAMPLES
            .iter()
            .filter(|e| e.title.contains("[CAM]") || e.id.starts_with("cam_"))
            .collect();
        assert!(cam_examples.len() >= 4, "expected at least 4 CAM examples");

        for ex in cam_examples {
            let cad = evaluate(ex.code, 1.0);
            assert!(
                cad.ok,
                "CAD eval failed for '{}': {:?}",
                ex.id, cad.diagnostics
            );
            assert!(cad.has_cam, "expected has_cam=true for '{}'", ex.id);
            assert!(
                !cad.cam_setups.is_empty(),
                "expected >=1 setup for '{}'",
                ex.id
            );

            for setup in &cad.cam_setups {
                let t0 = std::time::Instant::now();
                let cam = evaluate_cam_setup(ex.code, setup.index, None, None);
                println!(
                    "CAM '{}'[{} '{}']: ok={} ops={} segs={} time={:.1}s vol={:.0}mm3 coll={} gouge={} gcode_lines={} ({:.0}ms)",
                    ex.id,
                    setup.index,
                    setup.name,
                    cam.ok,
                    cam.stats.op_count,
                    cam.stats.segment_count,
                    cam.stats.total_time_s,
                    cam.stats.removed_volume,
                    cam.stats.collision_count,
                    cam.stats.gouge_count,
                    cam.stats.gcode_lines,
                    t0.elapsed().as_secs_f64() * 1000.0
                );
                for d in &cam.diagnostics {
                    println!("  diag [{}]: {}", d.severity, d.message);
                }
                assert!(
                    cam.ok,
                    "CAM build failed for '{}' setup '{}': {:?}",
                    ex.id, setup.name, cam.diagnostics
                );
                assert_eq!(
                    cam.stats.collision_count, 0,
                    "unexpected rapid collision in '{}' setup '{}'",
                    ex.id, setup.name
                );
                assert_eq!(
                    cam.stats.gouge_count, 0,
                    "unexpected target gouge in '{}' setup '{}'",
                    ex.id, setup.name
                );
                assert!(
                    cam.ghost_mesh.is_some(),
                    "expected ghost_mesh for '{}'",
                    ex.id
                );
                assert!(cam.stats.segment_count > 10);
                assert!(cam.stats.removed_volume > 10.0);
                assert!(!cam.final_stock.positions.is_empty());
                assert!(cam.gcode.contains("G0") || cam.gcode.contains("G00"));
                assert!(cam.gcode.contains("G1") || cam.gcode.contains("G01"));

                // Verify instant re-posting across Grbl, LinuxCNC, and Haas
                let cached = cam.cached_program.as_ref().expect("cached program present");
                for pk in [
                    cam_post::PostKind::Grbl,
                    cam_post::PostKind::LinuxCnc,
                    cam_post::PostKind::Haas,
                ] {
                    let posted = cached.post(pk).expect("post dialect should succeed");
                    assert!(posted.lines().count() > 15, "empty G-code for {pk}");
                }

                // Verify CamSimPlayer forward + backward scrubbing produces valid meshes
                let mut player = CamSimPlayer::new(cam.timeline);
                let total = player.total_time_s();
                let mid = player.seek(total * 0.5);
                assert!(mid.mesh_dirty);
                let mid_mesh = player.build_stock_mesh();
                assert!(!mid_mesh.positions.is_empty());
                let back = player.seek(total * 0.1);
                assert!(back.mesh_dirty);
                let end = player.seek(total);
                assert!((end.time_s - total).abs() < 1e-3);
            }
        }
    }

    #[test]
    fn custom_tool_library_lookup_and_overrides_work() {
        let mut lib = default_tool_library();
        lib.push(ToolLibraryEntry {
            number: 42,
            name: "My Custom 5mm".into(),
            kind: "end_mill".into(),
            diameter: 5.0,
            flute_length: 20.0,
            length: 40.0,
            shank_diameter: 5.0,
            flutes: 3,
            corner_radius: 0.0,
            angle_deg: 90.0,
            tip_diameter: 0.0,
            tip_radius: 0.0,
            nominal_rpm: 13000.0,
            nominal_feed: 800.0,
            nominal_plunge_feed: 250.0,
        });
        let script = r#"
            let p = rect(30, 30).extrude(8, "p") - rect(16, 16).extrude(xy().translate(0, 0, 4), 5, "c");
            let t = tool("my custom 5mm", #{ feed: 1100 });
            let job = cam_job(p, #{ stock_margin: 2.0 });
            job.pocket(t, "c.start", #{ stepdown: 2.0 });
            show_cam(job);
        "#;
        let cam = evaluate_cam_setup(script, 0, None, Some(lib));
        assert!(cam.ok, "custom tool library failed: {:?}", cam.diagnostics);
        assert!(cam.gcode.contains("T42"));
        assert!(cam.gcode.contains("F1100"));
    }
}

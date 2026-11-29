pub mod bindings;
pub mod doc;
pub mod examples;
pub mod params;
pub mod tess;
pub mod types;

pub use doc::{
    disambiguate_names, next_unique_name, parse_script_name, sanitize_filename_stem,
    set_script_name,
};
pub use params::{ScriptParam, parse_params, update_param_in_script};

use std::{cell::RefCell, collections::BTreeSet, rc::Rc};

use rhai::{Array, Dynamic, EvalAltResult, Position, Scope};
use serde::{Deserialize, Serialize};

use crate::{
    bindings::{DEFAULT_PALETTE, build_engine},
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

fn run_script_to_items(
    script: &str,
) -> Result<(Vec<SceneItem>, Vec<String>), (Diagnostic, Vec<String>)> {
    let scene = Rc::new(RefCell::new(Vec::<SceneItem>::new()));
    let logs = Rc::new(RefCell::new(Vec::<String>::new()));

    let engine = build_engine(Some(scene.clone()), Some(logs.clone()));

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

    // If the user didn't call `show(...)`, collect the final returned Solid or [Solid, ...].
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
        }
    }

    Ok((items, logs.borrow().clone()))
}

/// Fast syntax-only validation (no geometry evaluation).
pub fn check_syntax(script: &str) -> Vec<Diagnostic> {
    let engine = build_engine(None, None);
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

/// Evaluate a Rhai CAD script, build exact B-rep solids via `springrep`, and tessellate for 3D display.
pub fn evaluate(script: &str, quality: f64) -> EvalResult {
    let (items, logs) = match run_script_to_items(script) {
        Ok(pair) => pair,
        Err((diag, logs)) => {
            return EvalResult {
                ok: false,
                parts: Vec::new(),
                diagnostics: vec![diag],
                logs,
                face_names: Vec::new(),
                stats: ModelStats::default(),
            };
        }
    };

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
    }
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
    let engine = build_engine(None, None);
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
                || matches!(name, "+" | "-" | "*" | "/" | "&" | "show" | "show_named")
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
    }
}

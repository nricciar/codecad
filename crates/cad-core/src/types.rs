use std::sync::Arc;

use rhai::{Array, Dynamic, EvalAltResult, Position};
use springrep::{
    loft::Section,
    math::{Frame, Vec2, Vec3},
    profile::{NamedSegment, Profile},
    sweep::Leg,
    topo::Brep,
};

pub type RhaiResult<T> = Result<T, Box<EvalAltResult>>;

pub fn cad_err(msg: impl std::fmt::Display) -> Box<EvalAltResult> {
    EvalAltResult::ErrorRuntime(msg.to_string().into(), Position::NONE).into()
}

pub fn to_f64(val: Dynamic) -> RhaiResult<f64> {
    if let Ok(f) = val.as_float() {
        if f.is_finite() {
            return Ok(f);
        }
        return Err(cad_err("expected a finite number"));
    }
    if let Ok(i) = val.as_int() {
        return Ok(i as f64);
    }
    Err(cad_err(format!("expected number, got {}", val.type_name())))
}

pub fn to_usize(val: Dynamic) -> RhaiResult<usize> {
    let i = val
        .as_int()
        .map_err(|_| cad_err(format!("expected integer, got {}", val.type_name())))?;
    usize::try_from(i).map_err(|_| cad_err("expected non-negative integer"))
}

pub fn to_vec2(val: Dynamic) -> RhaiResult<Vec2> {
    if let Some(v) = val.clone().try_cast::<CadVec2>() {
        return Ok(v.0);
    }
    if let Some(arr) = val.clone().try_cast::<Array>()
        && arr.len() == 2
    {
        return Ok(Vec2::new(
            to_f64(arr[0].clone())?,
            to_f64(arr[1].clone())?,
        ));
    }
    Err(cad_err(format!(
        "expected vec2 or [x, y], got {}",
        val.type_name()
    )))
}

pub fn to_vec3(val: Dynamic) -> RhaiResult<Vec3> {
    if let Some(v) = val.clone().try_cast::<CadVec3>() {
        return Ok(v.0);
    }
    if let Some(arr) = val.clone().try_cast::<Array>()
        && arr.len() == 3
    {
        return Ok(Vec3::new(
            to_f64(arr[0].clone())?,
            to_f64(arr[1].clone())?,
            to_f64(arr[2].clone())?,
        ));
    }
    Err(cad_err(format!(
        "expected vec3 or [x, y, z], got {}",
        val.type_name()
    )))
}

pub fn to_string_list(val: Dynamic) -> RhaiResult<Vec<String>> {
    if let Ok(s) = val.clone().into_string() {
        return Ok(vec![s]);
    }
    if let Some(arr) = val.clone().try_cast::<Array>() {
        let mut out = Vec::with_capacity(arr.len());
        for item in arr {
            let s = item
                .into_string()
                .map_err(|_| cad_err("expected array of strings"))?;
            out.push(s);
        }
        return Ok(out);
    }
    Err(cad_err(format!(
        "expected string or array of strings, got {}",
        val.type_name()
    )))
}

/// Accepts either `["a.end", "b.side"]` or `[["a.end", "b.side"], ["c.top", "d.side"]]`.
pub fn to_face_pairs(val: Dynamic) -> RhaiResult<Vec<(String, String)>> {
    let arr = val
        .try_cast::<Array>()
        .ok_or_else(|| cad_err("expected edge pair [face_a, face_b] or array of pairs"))?;
    if arr.is_empty() {
        return Ok(Vec::new());
    }
    // Single pair of two strings?
    if arr.len() == 2 && arr[0].is_string() && arr[1].is_string() {
        let a = arr[0].clone().into_string().map_err(cad_err)?;
        let b = arr[1].clone().into_string().map_err(cad_err)?;
        return Ok(vec![(a, b)]);
    }
    let mut pairs = Vec::with_capacity(arr.len());
    for item in arr {
        let pair = item
            .try_cast::<Array>()
            .ok_or_else(|| cad_err("each edge selector must be [face_a, face_b]"))?;
        if pair.len() != 2 {
            return Err(cad_err("each edge selector must have exactly 2 face names"));
        }
        let a = pair[0]
            .clone()
            .into_string()
            .map_err(|_| cad_err("face selector names must be strings"))?;
        let b = pair[1]
            .clone()
            .into_string()
            .map_err(|_| cad_err("face selector names must be strings"))?;
        pairs.push((a, b));
    }
    Ok(pairs)
}

#[derive(Clone, Copy, Debug)]
pub struct CadVec2(pub Vec2);

#[derive(Clone, Copy, Debug)]
pub struct CadVec3(pub Vec3);

#[derive(Clone, Copy, Debug)]
pub struct CadFrame(pub Frame);

#[derive(Clone, Debug)]
pub struct CadProfile(pub Arc<Profile>);

#[derive(Clone, Debug)]
pub struct CadSketch {
    pub cursor: Option<Vec2>,
    pub start: Option<Vec2>,
    pub segments: Vec<NamedSegment>,
    pub next_index: usize,
}

impl Default for CadSketch {
    fn default() -> Self {
        Self {
            cursor: None,
            start: None,
            segments: Vec::new(),
            next_index: 0,
        }
    }
}

#[derive(Clone, Debug)]
pub struct CadLeg(pub Leg);

#[derive(Clone, Debug)]
pub struct CadSection(pub Section);

#[derive(Clone, Debug)]
pub struct CadSolid(pub Arc<Brep>);

#[derive(Clone, Debug)]
pub struct SceneItem {
    pub name: String,
    pub color: String,
    pub solid: CadSolid,
}

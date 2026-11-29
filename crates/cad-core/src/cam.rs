use std::collections::{BTreeSet, HashMap};

use cam_cldata::{ArcDir, MoveKind, Point3, Program, SpindleDir, Step};
use cam_geo::{Arc, Contour, Point};
use cam_model::{
    Axis, ChamferOp, ClearParams, Clearing, Comp, CutDir, Document, DrillOp, EngraveOp, Envelope,
    FaceOp, Heights, Lead, Machine, Operation, Plunge, PocketOp, ProfileOp, Setup, Side, Stock,
    Tool, ToolKind,
};
use cam_post::{PostKind, PostOptions, WorkOffset};
use cam_sim::{Heightfield, ProfileShape, SimOptions, SimTool, SurfaceMesh, ToolProfile};
use cam_toolpath::{CancelToken, Severity, build_job};
use rhai::{Array, Dynamic, Map};
use serde::{Deserialize, Serialize};
use springrep::measure;

use crate::{
    Diagnostic,
    cam_geom::{
        extract_cylindrical_holes, extract_planar_region, extract_silhouette, profile_to_polygon,
        rasterize_target_heightfield,
    },
    tess::{PartMesh, tessellate_item},
    types::{
        CadProfile, CadSolid, RhaiResult, SceneItem, cad_err, to_f64, to_string_list, to_vec2,
    },
};

// =========================================================================
// Rhai-exposed CAM types
// =========================================================================

#[derive(Clone, Debug)]
pub struct CadCamTool {
    pub tool: Tool,
}

impl CadCamTool {
    pub fn new(diameter: f64, kind: ToolKind, opts: Option<&Map>) -> RhaiResult<Self> {
        if !(diameter.is_finite() && diameter > 0.0) {
            return Err(cad_err("tool diameter must be > 0"));
        }
        let default_flute = match kind {
            ToolKind::Drill { .. } => (diameter * 6.0).max(25.0),
            _ => (diameter * 3.0).max(12.0),
        };
        let default_len = (default_flute + 15.0).max(30.0);
        let default_rpm = match kind {
            ToolKind::Drill { .. } => 4500.0,
            ToolKind::FaceMill => 6000.0,
            _ => 12000.0,
        };
        let default_feed: f64 = match kind {
            ToolKind::Drill { .. } => 250.0,
            ToolKind::FaceMill => 1200.0,
            ToolKind::ChamferMill { .. } | ToolKind::VBit { .. } => 600.0,
            _ => 900.0,
        };
        let default_plunge = (default_feed * 0.35).max(120.0);
        let default_flutes = match kind {
            ToolKind::Drill { .. } => 2,
            ToolKind::FaceMill => 4,
            _ => 3,
        };

        let mut tool = Tool {
            number: 0, // auto-assigned when attached to a job unless specified
            diameter,
            length: default_len,
            flute_length: default_flute,
            shank_diameter: diameter,
            neck_length: 0.0,
            neck_diameter: 0.0,
            flutes: default_flutes,
            cutting_direction: CutDir::Up,
            nominal_rpm: default_rpm,
            nominal_feed: default_feed,
            nominal_plunge_feed: default_plunge,
            kind,
        };

        if let Some(m) = opts {
            if let Some(v) = map_opt_f64(m, "number")? {
                tool.number = v.max(0.0).round() as u32;
            }
            if let Some(v) = map_opt_f64(m, "flute_len")?.or(map_opt_f64(m, "flute_length")?) {
                if v <= 0.0 {
                    return Err(cad_err("flute_len must be > 0"));
                }
                tool.flute_length = v;
                tool.length = tool.length.max(v + 10.0);
            }
            if let Some(v) = map_opt_f64(m, "length")? {
                if v <= 0.0 {
                    return Err(cad_err("tool length must be > 0"));
                }
                tool.length = v;
            }
            if let Some(v) = map_opt_f64(m, "shank")?.or(map_opt_f64(m, "shank_diameter")?) {
                if v > 0.0 {
                    tool.shank_diameter = v;
                }
            }
            if let Some(v) = map_opt_f64(m, "flutes")? {
                tool.flutes = v.max(1.0).round() as u32;
            }
            if let Some(v) = map_opt_f64(m, "rpm")? {
                tool.nominal_rpm = v.max(0.0);
            }
            if let Some(v) = map_opt_f64(m, "feed")? {
                tool.nominal_feed = v.max(1.0);
            }
            if let Some(v) = map_opt_f64(m, "plunge")?.or(map_opt_f64(m, "plunge_feed")?) {
                tool.nominal_plunge_feed = v.max(1.0);
            }
            if let Some(v) = map_opt_f64(m, "tip_diameter")? {
                if let ToolKind::ChamferMill { tip_diameter, .. } = &mut tool.kind {
                    *tip_diameter = v.max(0.0);
                }
            }
            if let Some(v) = map_opt_f64(m, "tip_radius")? {
                if let ToolKind::VBit { tip_radius, .. } = &mut tool.kind {
                    *tip_radius = v.max(0.0);
                }
            }
        }

        Ok(Self { tool })
    }
}

#[derive(Clone, Debug)]
pub struct CadCamJob {
    pub name: String,
    pub solid: CadSolid,
    pub part_min: [f64; 3],
    pub part_max: [f64; 3],
    /// Raw stock bounds in CAD coordinates.
    pub stock_min_cad: [f64; 3],
    pub stock_max_cad: [f64; 3],
    /// CAD Z coordinate that maps to CAM Z = 0.0 (top of stock).
    pub stock_top_z: f64,
    /// XY point in CAD space that becomes G-code (0, 0).
    pub origin_xy: [f64; 2],
    pub heights: Heights,
    pub spindle_rpm: f64,
    pub default_post: PostKind,
    pub sim_resolution: Option<f64>,
    pub tools: Vec<Tool>,
    pub operations: Vec<Operation>,
    pub op_labels: Vec<(u32, String)>,
    pub next_op_id: u32,
}

impl CadCamJob {
    pub fn new(solid: CadSolid, opts: Option<&Map>) -> RhaiResult<Self> {
        let bb = measure::bbox(&solid.0);
        if bb.is_empty() {
            return Err(cad_err("cannot create CAM job for an empty solid"));
        }
        let part_min = bb.min.to_array();
        let part_max = bb.max.to_array();

        let mut name = "CodeCAD Job".to_string();
        let mut margin_x = 3.0;
        let mut margin_y = 3.0;
        let mut stock_top_extra = 0.0;
        let mut stock_bottom_extra = 0.0;
        let mut clearance = 10.0;
        let mut retract = 2.0;
        let mut spindle_rpm = 12000.0;
        let mut default_post = PostKind::Grbl;
        let mut sim_resolution = None;
        let mut origin_mode = "center".to_string();
        let mut explicit_origin: Option<[f64; 2]> = None;

        if let Some(m) = opts {
            if let Some(s) = map_opt_str(m, "name")? {
                name = s;
            }
            if let Some(v) = map_opt_f64(m, "stock_margin")? {
                margin_x = v.max(0.0);
                margin_y = v.max(0.0);
            }
            if let Some(v) = map_opt_f64(m, "stock_x")? {
                margin_x = v.max(0.0);
            }
            if let Some(v) = map_opt_f64(m, "stock_y")? {
                margin_y = v.max(0.0);
            }
            if let Some(v) = map_opt_f64(m, "stock_top")? {
                stock_top_extra = v.max(0.0);
            }
            if let Some(v) = map_opt_f64(m, "stock_bottom")? {
                stock_bottom_extra = v.max(0.0);
            }
            if let Some(v) = map_opt_f64(m, "clearance")? {
                clearance = v.max(1.0);
            }
            if let Some(v) = map_opt_f64(m, "retract")? {
                retract = v.max(0.5);
            }
            if let Some(v) = map_opt_f64(m, "rpm")?.or(map_opt_f64(m, "spindle_rpm")?) {
                spindle_rpm = v.max(100.0);
            }
            if let Some(s) = map_opt_str(m, "post")? {
                default_post = parse_post_kind(&s)?;
            }
            if let Some(v) = map_opt_f64(m, "sim_resolution")? {
                if v > 0.05 {
                    sim_resolution = Some(v);
                }
            }
            if let Some(val) = m.get("origin") {
                if let Ok(s) = val.clone().into_string() {
                    origin_mode = s.to_lowercase();
                } else {
                    let v = to_vec2(val.clone())?;
                    explicit_origin = Some([v.x, v.y]);
                }
            }
        }

        if clearance <= retract {
            clearance = retract + 3.0;
        }

        let stock_min_cad = [
            part_min[0] - margin_x,
            part_min[1] - margin_y,
            part_min[2] - stock_bottom_extra,
        ];
        let stock_max_cad = [
            part_max[0] + margin_x,
            part_max[1] + margin_y,
            part_max[2] + stock_top_extra,
        ];
        let stock_top_z = stock_max_cad[2];

        let origin_xy = if let Some(pt) = explicit_origin {
            pt
        } else {
            match origin_mode.as_str() {
                "bottom_left" | "bl" | "min" => [stock_min_cad[0], stock_min_cad[1]],
                "part_zero" | "zero" => [0.0, 0.0],
                _ => [
                    0.5 * (stock_min_cad[0] + stock_max_cad[0]),
                    0.5 * (stock_min_cad[1] + stock_max_cad[1]),
                ],
            }
        };

        Ok(Self {
            name,
            solid,
            part_min,
            part_max,
            stock_min_cad,
            stock_max_cad,
            stock_top_z,
            origin_xy,
            heights: Heights::new(clearance, retract, 0.0),
            spindle_rpm,
            default_post,
            sim_resolution,
            tools: Vec::new(),
            operations: Vec::new(),
            op_labels: Vec::new(),
            next_op_id: 0,
        })
    }

    fn register_tool(&mut self, incoming: &CadCamTool) -> u32 {
        // Reuse an already-registered identical tool (ignoring number if unset)
        if incoming.tool.number > 0 {
            if let Some(existing) = self.tools.iter().find(|t| t.number == incoming.tool.number) {
                return existing.number;
            }
            self.tools.push(incoming.tool);
            return incoming.tool.number;
        }

        for t in &self.tools {
            if (t.diameter - incoming.tool.diameter).abs() < 1e-6
                && t.kind == incoming.tool.kind
                && (t.flute_length - incoming.tool.flute_length).abs() < 1e-6
                && (t.nominal_rpm - incoming.tool.nominal_rpm).abs() < 1e-3
                && (t.nominal_feed - incoming.tool.nominal_feed).abs() < 1e-3
            {
                return t.number;
            }
        }

        let next_num = self.tools.iter().map(|t| t.number).max().unwrap_or(0) + 1;
        let mut t = incoming.tool;
        t.number = next_num;
        self.tools.push(t);
        next_num
    }

    fn alloc_op_id(&mut self, label: String) -> u32 {
        let id = self.next_op_id;
        self.next_op_id += 1;
        self.op_labels.push((id, label));
        id
    }

    fn stock_rect_contour(&self) -> Contour {
        Contour::new(vec![
            Point::new(self.stock_min_cad[0], self.stock_min_cad[1]),
            Point::new(self.stock_max_cad[0], self.stock_min_cad[1]),
            Point::new(self.stock_max_cad[0], self.stock_max_cad[1]),
            Point::new(self.stock_min_cad[0], self.stock_max_cad[1]),
        ])
    }

    /// Face top of stock down to the part top (or explicit depth / named planar face).
    pub fn add_face(&mut self, tool: &CadCamTool, opts: Option<&Map>) -> RhaiResult<()> {
        let tool_num = self.register_tool(tool);
        let default_depth = (self.stock_top_z - self.part_max[2]).max(0.0);

        let mut depth = default_depth;
        let mut stepdown = (tool.tool.diameter * 0.25).clamp(0.5, 2.0);
        let mut overlap = 0.35;
        let mut overshoot = tool.tool.radius() * 0.5;
        let mut direction = Axis::X;
        let mut feed = tool.tool.nominal_feed.max(100.0);
        let mut plunge_feed = tool.tool.nominal_plunge_feed.max(60.0);
        let mut rpm = tool.tool.nominal_rpm;
        let mut label = "Face Stock".to_string();

        if let Some(m) = opts {
            if let Some(s) = map_opt_str(m, "name")? {
                label = s;
            }
            if let Some(face_name) = map_opt_str(m, "face")? {
                let extracted =
                    extract_planar_region(&self.solid.0, &[face_name], false).map_err(cad_err)?;
                depth = (self.stock_top_z - extracted.z_cad).max(0.0);
            }
            if let Some(v) = map_opt_f64(m, "depth")? {
                depth = v;
            }
            if let Some(v) = map_opt_f64(m, "stepdown")? {
                stepdown = v;
            }
            if let Some(v) = map_opt_f64(m, "overlap")? {
                overlap = v;
            }
            if let Some(v) = map_opt_f64(m, "overshoot")? {
                overshoot = v;
            }
            if let Some(s) = map_opt_str(m, "direction")? {
                direction = match s.to_lowercase().as_str() {
                    "y" => Axis::Y,
                    _ => Axis::X,
                };
            }
            if let Some(v) = map_opt_f64(m, "feed")? {
                feed = v;
            }
            if let Some(v) = map_opt_f64(m, "plunge_feed")? {
                plunge_feed = v;
            }
            if let Some(v) = map_opt_f64(m, "rpm")? {
                rpm = v;
            }
        }

        if depth <= 1e-6 {
            return Err(cad_err(
                "face depth is 0 mm — set `stock_top` > 0 in cam_job(...) or pass `depth` in face(...)",
            ));
        }

        let id = self.alloc_op_id(label);
        self.operations.push(Operation::Face(FaceOp {
            id,
            tool: tool_num,
            boundary: self.stock_rect_contour(),
            start_offset: 0.0,
            depth,
            stepdown,
            overlap,
            overshoot,
            direction,
            spindle_rpm: rpm,
            work_offset: 1,
            feed,
            plunge_feed,
        }));
        Ok(())
    }

    /// Clear a closed pocket (with automatic island preservation & optional 2D adaptive clearing).
    pub fn add_pocket(
        &mut self,
        tool: &CadCamTool,
        target: Dynamic,
        opts: Option<&Map>,
    ) -> RhaiResult<()> {
        let tool_num = self.register_tool(tool);

        let (polys, inferred_depth, target_desc) = if let Some(prof) =
            target.clone().try_cast::<CadProfile>()
        {
            let poly = profile_to_polygon(&prof.0).map_err(cad_err)?;
            (vec![poly], None, "profile".to_string())
        } else {
            let names = to_string_list(target)?;
            let extracted = extract_planar_region(&self.solid.0, &names, true).map_err(cad_err)?;
            let d = (self.stock_top_z - extracted.z_cad).max(0.0);
            (extracted.polygons, Some(d), names.join(", "))
        };

        let mut depth = inferred_depth.unwrap_or(0.0);
        let mut stepdown = (tool.tool.diameter * 0.4).clamp(0.5, 4.0);
        let mut overlap = 0.45;
        let mut finish = 0.0;
        let mut engagement = 0.0;
        let mut climb = true;
        let mut feed = tool.tool.nominal_feed.max(100.0);
        let mut plunge_feed = tool.tool.nominal_plunge_feed.max(60.0);
        let mut rpm = tool.tool.nominal_rpm;
        let mut plunge = Plunge::Helix {
            radius: (tool.tool.radius() * 0.45).max(0.5),
            pitch: 1.0,
        };
        let mut lead_in = Lead::None;
        let mut lead_out = Lead::None;
        let mut base_label = format!("Pocket ({target_desc})");

        if let Some(m) = opts {
            if let Some(s) = map_opt_str(m, "name")? {
                base_label = s;
            }
            if let Some(v) = map_opt_f64(m, "depth")? {
                depth = v;
            }
            if let Some(v) = map_opt_f64(m, "stepdown")? {
                stepdown = v;
            }
            if let Some(v) = map_opt_f64(m, "overlap")? {
                overlap = v;
            }
            if let Some(v) = map_opt_f64(m, "stepover")? {
                overlap = (1.0 - v / tool.tool.diameter).clamp(0.05, 0.95);
            }
            if let Some(v) = map_opt_f64(m, "finish")?.or(map_opt_f64(m, "offset")?) {
                finish = v.max(0.0);
            }
            if let Some(b) = map_opt_bool(m, "adaptive")?
                && b
            {
                engagement = (tool.tool.diameter * 0.25).max(0.5);
            }
            if let Some(v) = map_opt_f64(m, "engagement")? {
                engagement = v.max(0.0);
            }
            if let Some(b) = map_opt_bool(m, "climb")? {
                climb = b;
            }
            if let Some(v) = map_opt_f64(m, "feed")? {
                feed = v;
            }
            if let Some(v) = map_opt_f64(m, "plunge_feed")? {
                plunge_feed = v;
            }
            if let Some(v) = map_opt_f64(m, "rpm")? {
                rpm = v;
            }
            if let Some(val) = m.get("plunge") {
                plunge = parse_plunge(val, tool.tool.radius())?;
            }
            if let Some(val) = m.get("lead_in") {
                lead_in = parse_lead(val)?;
            }
            if let Some(val) = m.get("lead_out") {
                lead_out = parse_lead(val)?;
            }
        }

        if depth <= 1e-6 {
            return Err(cad_err(format!(
                "pocket '{target_desc}' has depth <= 0 (pass `depth` in opts or pick a recessed floor face)"
            )));
        }

        let is_adaptive = engagement > 0.0 && climb;
        if is_adaptive && base_label.starts_with("Pocket (") {
            base_label = format!("Adaptive Pocket ({target_desc})");
        }

        for (idx, poly) in polys.into_iter().enumerate() {
            let label = if idx == 0 {
                base_label.clone()
            } else {
                format!("{base_label} #{}", idx + 1)
            };
            let id = self.alloc_op_id(label);
            self.operations.push(Operation::Pocket(PocketOp {
                id,
                tool: tool_num,
                boundary: poly.outer().clone(),
                islands: poly.holes().to_vec(),
                depth,
                spindle_rpm: rpm,
                work_offset: 1,
                start: None,
                clear: ClearParams {
                    stepdown,
                    overlap,
                    offset: finish,
                    feed,
                    plunge_feed,
                    plunge,
                    lead_in,
                    lead_out,
                    lead_overlap: 0.0,
                    clearing: Clearing { engagement, climb },
                },
            }));
        }

        Ok(())
    }

    /// Profile (contour) around a named face boundary, part silhouette, or 2D Profile.
    pub fn add_profile(
        &mut self,
        tool: &CadCamTool,
        target: Option<Dynamic>,
        opts: Option<&Map>,
    ) -> RhaiResult<()> {
        let tool_num = self.register_tool(tool);
        let default_full_depth = (self.stock_top_z - self.part_min[2]).max(0.0);

        let (chains, inferred_depth, target_desc) = match target {
            None => {
                let sil = extract_silhouette(&self.solid.0).map_err(cad_err)?;
                (
                    vec![sil.outer().clone()],
                    default_full_depth,
                    "silhouette".to_string(),
                )
            }
            Some(t) => {
                if let Some(prof) = t.clone().try_cast::<CadProfile>() {
                    let poly = profile_to_polygon(&prof.0).map_err(cad_err)?;
                    (
                        vec![poly.outer().clone()],
                        default_full_depth,
                        "profile".to_string(),
                    )
                } else {
                    let names = to_string_list(t)?;
                    if names.len() == 1 && names[0].eq_ignore_ascii_case("silhouette") {
                        let sil = extract_silhouette(&self.solid.0).map_err(cad_err)?;
                        (
                            vec![sil.outer().clone()],
                            default_full_depth,
                            "silhouette".to_string(),
                        )
                    } else {
                        let extracted =
                            extract_planar_region(&self.solid.0, &names, false).map_err(cad_err)?;
                        let chains: Vec<Contour> = extracted
                            .polygons
                            .into_iter()
                            .map(|p| p.outer().clone())
                            .collect();
                        // If user selected a top face (near part_max.z), profile all the way
                        // to part bottom; if they selected a recessed face, profile to its Z.
                        let d = if (extracted.z_cad - self.part_max[2]).abs() < 1e-2 {
                            default_full_depth
                        } else {
                            (self.stock_top_z - extracted.z_cad).max(0.0)
                        };
                        (chains, d, names.join(", "))
                    }
                }
            }
        };

        let mut depth = inferred_depth;
        let mut side = Side::Outside;
        let mut stepdown = (tool.tool.diameter * 0.5).clamp(0.5, 5.0);
        let mut stepover = 0.0;
        let mut finish = 0.0;
        let mut engagement = 0.0;
        let mut climb = true;
        let mut feed = tool.tool.nominal_feed.max(100.0);
        let mut plunge_feed = tool.tool.nominal_plunge_feed.max(60.0);
        let mut rpm = tool.tool.nominal_rpm;
        let mut plunge = Plunge::Ramp { angle_deg: 3.0 };
        let mut lead_in = Lead::Arc {
            radius: (tool.tool.radius() * 0.6).max(1.0),
        };
        let mut lead_out = Lead::Arc {
            radius: (tool.tool.radius() * 0.6).max(1.0),
        };
        let mut lead_overlap = 0.5;
        let mut base_label = format!("Profile ({target_desc})");

        if let Some(m) = opts {
            if let Some(s) = map_opt_str(m, "name")? {
                base_label = s;
            }
            if let Some(s) = map_opt_str(m, "side")? {
                side = parse_side(&s)?;
            }
            if let Some(v) = map_opt_f64(m, "depth")? {
                depth = v;
            }
            if let Some(v) = map_opt_f64(m, "stepdown")? {
                stepdown = v;
            }
            if let Some(v) = map_opt_f64(m, "stepover")? {
                stepover = v.max(0.0);
            }
            if let Some(v) = map_opt_f64(m, "finish")?.or(map_opt_f64(m, "offset")?) {
                finish = v.max(0.0);
            }
            if let Some(b) = map_opt_bool(m, "adaptive")?
                && b
            {
                engagement = (tool.tool.diameter * 0.25).max(0.5);
                if stepover <= 0.0 {
                    stepover = engagement;
                }
            }
            if let Some(v) = map_opt_f64(m, "engagement")? {
                engagement = v.max(0.0);
                if engagement > 0.0 && stepover <= 0.0 {
                    stepover = engagement;
                }
            }
            if let Some(b) = map_opt_bool(m, "climb")? {
                climb = b;
            }
            if let Some(v) = map_opt_f64(m, "feed")? {
                feed = v;
            }
            if let Some(v) = map_opt_f64(m, "plunge_feed")? {
                plunge_feed = v;
            }
            if let Some(v) = map_opt_f64(m, "rpm")? {
                rpm = v;
            }
            if let Some(val) = m.get("plunge") {
                plunge = parse_plunge(val, tool.tool.radius())?;
            }
            if let Some(val) = m.get("lead_in") {
                lead_in = parse_lead(val)?;
            }
            if let Some(val) = m.get("lead_out") {
                lead_out = parse_lead(val)?;
            }
            if let Some(v) = map_opt_f64(m, "lead_overlap")? {
                lead_overlap = v.max(0.0);
            }
        }

        if depth <= 1e-6 {
            return Err(cad_err("profile depth must be > 0"));
        }

        for (idx, chain) in chains.into_iter().enumerate() {
            let label = if idx == 0 {
                base_label.clone()
            } else {
                format!("{base_label} #{}", idx + 1)
            };
            let id = self.alloc_op_id(label);
            self.operations.push(Operation::Profile(ProfileOp {
                id,
                tool: tool_num,
                chain,
                side,
                comp: Comp::Computed,
                offset: finish,
                depth,
                stepdown,
                stepover,
                spindle_rpm: rpm,
                work_offset: 1,
                feed,
                plunge_feed,
                start: None,
                lead_in,
                lead_out,
                lead_overlap,
                plunge,
                clearing: Clearing { engagement, climb },
            }));
        }

        Ok(())
    }

    /// Drill vertical cylindrical holes matched by face name(s) or explicit `[[x, y], ...]` points.
    pub fn add_drill(
        &mut self,
        tool: &CadCamTool,
        target: Dynamic,
        opts: Option<&Map>,
    ) -> RhaiResult<()> {
        let tool_num = self.register_tool(tool);

        let (points, inferred_depth, inferred_start_offset, target_desc) = if let Some(arr) =
            target.clone().try_cast::<Array>()
            && !arr.is_empty()
            && !arr[0].is_string()
        {
            let mut pts = Vec::with_capacity(arr.len());
            for item in arr {
                let v = to_vec2(item)?;
                pts.push([v.x, v.y]);
            }
            let d = (self.stock_top_z - self.part_min[2]).max(0.0);
            let desc = format!("{} pts", pts.len());
            (pts, d, 0.0, desc)
        } else {
            let names = to_string_list(target)?;
            let holes = extract_cylindrical_holes(&self.solid.0, &names).map_err(cad_err)?;
            let z_top = holes
                .iter()
                .map(|h| h.z_top)
                .fold(f64::NEG_INFINITY, f64::max);
            let z_bot = holes
                .iter()
                .map(|h| h.z_bottom)
                .fold(f64::INFINITY, f64::min);
            // Start at stock top or top of hole (whichever is safer: stock top = 0.0).
            let start_offset = (z_top - self.stock_top_z).min(0.0);
            let mut depth = (self.stock_top_z + start_offset - z_bot).max(0.0);
            // If this is a through-hole reaching the bottom of the part, add conical drill-tip
            // breakthrough so the full cylindrical diameter cleanly clears the bottom face!
            if z_bot <= self.part_min[2] + 0.05
                && let ToolKind::Drill { point_angle_deg } = tool.tool.kind
            {
                let half = (point_angle_deg * 0.5).to_radians().tan();
                if half > 1e-4 {
                    let tip_len = tool.tool.radius() / half;
                    depth += tip_len + 0.4;
                }
            }
            let pts: Vec<[f64; 2]> = holes.iter().map(|h| h.center).collect();
            (pts, depth, start_offset, names.join(", "))
        };

        let mut depth = inferred_depth;
        let mut start_offset = inferred_start_offset;
        let mut peck: Option<f64> = None;
        let mut dwell: Option<f64> = None;
        let mut feed = tool.tool.nominal_feed.max(60.0);
        let mut rpm = tool.tool.nominal_rpm;
        let mut label = format!("Drill ({target_desc})");

        if let Some(m) = opts {
            if let Some(s) = map_opt_str(m, "name")? {
                label = s;
            }
            if let Some(v) = map_opt_f64(m, "depth")? {
                depth = v;
            }
            if let Some(v) = map_opt_f64(m, "start_offset")? {
                start_offset = v;
            }
            if let Some(v) = map_opt_f64(m, "peck")?
                && v > 0.0
            {
                peck = Some(v);
            }
            if let Some(v) = map_opt_f64(m, "dwell")?
                && v > 0.0
            {
                dwell = Some(v);
            }
            if let Some(v) = map_opt_f64(m, "feed")? {
                feed = v;
            }
            if let Some(v) = map_opt_f64(m, "rpm")? {
                rpm = v;
            }
        }

        if depth <= 1e-6 {
            return Err(cad_err("drill depth must be > 0"));
        }

        let id = self.alloc_op_id(label);
        self.operations.push(Operation::Drill(DrillOp {
            id,
            tool: tool_num,
            points,
            depth,
            start_offset,
            peck,
            dwell,
            spindle_rpm: rpm,
            work_offset: 1,
            feed,
        }));
        Ok(())
    }

    /// Chamfer (bevel) the closed edge of a named planar face or Profile using a chamfer mill or V-bit.
    pub fn add_chamfer(
        &mut self,
        tool: &CadCamTool,
        target: Dynamic,
        opts: Option<&Map>,
    ) -> RhaiResult<()> {
        let tool_num = self.register_tool(tool);

        let (chains, inferred_top_cam, target_desc) =
            if let Some(prof) = target.clone().try_cast::<CadProfile>() {
                let poly = profile_to_polygon(&prof.0).map_err(cad_err)?;
                let top_cam = self.part_max[2] - self.stock_top_z;
                (vec![poly.outer().clone()], top_cam, "profile".to_string())
            } else {
                let names = to_string_list(target)?;
                if names.len() == 1 && names[0].eq_ignore_ascii_case("silhouette") {
                    let sil = extract_silhouette(&self.solid.0).map_err(cad_err)?;
                    let top_cam = self.part_max[2] - self.stock_top_z;
                    (vec![sil.outer().clone()], top_cam, "silhouette".to_string())
                } else {
                    let extracted =
                        extract_planar_region(&self.solid.0, &names, false).map_err(cad_err)?;
                    let top_cam = extracted.z_cad - self.stock_top_z;
                    let chains: Vec<Contour> = extracted
                        .polygons
                        .into_iter()
                        .map(|p| p.outer().clone())
                        .collect();
                    (chains, top_cam, names.join(", "))
                }
            };

        let mut side = Side::Outside;
        let mut width = 0.75;
        let mut top = inferred_top_cam;
        let mut depth = 0.0;
        let mut feed = tool.tool.nominal_feed.max(100.0);
        let mut plunge_feed = tool.tool.nominal_plunge_feed.max(60.0);
        let mut rpm = tool.tool.nominal_rpm;
        let mut base_label = format!("Chamfer ({target_desc})");

        if let Some(m) = opts {
            if let Some(s) = map_opt_str(m, "name")? {
                base_label = s;
            }
            if let Some(s) = map_opt_str(m, "side")? {
                side = parse_side(&s)?;
            }
            if let Some(v) = map_opt_f64(m, "width")? {
                width = v;
            }
            if let Some(v) = map_opt_f64(m, "top_z")? {
                top = v - self.stock_top_z;
            }
            if let Some(v) = map_opt_f64(m, "depth")? {
                depth = v.max(0.0);
            }
            if let Some(v) = map_opt_f64(m, "feed")? {
                feed = v;
            }
            if let Some(v) = map_opt_f64(m, "plunge_feed")? {
                plunge_feed = v;
            }
            if let Some(v) = map_opt_f64(m, "rpm")? {
                rpm = v;
            }
        }

        for (idx, chain) in chains.into_iter().enumerate() {
            let label = if idx == 0 {
                base_label.clone()
            } else {
                format!("{base_label} #{}", idx + 1)
            };
            let id = self.alloc_op_id(label);
            self.operations.push(Operation::Chamfer(ChamferOp {
                id,
                tool: tool_num,
                chain,
                side,
                width,
                top,
                depth,
                step: 0.0,
                gradual: false,
                spindle_rpm: rpm,
                work_offset: 1,
                feed,
                plunge_feed,
                start: None,
                lead_in: Lead::None,
                lead_out: Lead::None,
                lead_overlap: 0.0,
            }));
        }
        Ok(())
    }

    /// Engrave along a closed Profile or planar face boundary using a V-bit.
    pub fn add_engrave(
        &mut self,
        tool: &CadCamTool,
        target: Dynamic,
        opts: Option<&Map>,
    ) -> RhaiResult<()> {
        let tool_num = self.register_tool(tool);

        let (chains, inferred_top_cam, target_desc) =
            if let Some(prof) = target.clone().try_cast::<CadProfile>() {
                let poly = profile_to_polygon(&prof.0).map_err(cad_err)?;
                let top_cam = self.part_max[2] - self.stock_top_z;
                (vec![poly.outer().clone()], top_cam, "profile".to_string())
            } else {
                let names = to_string_list(target)?;
                if names.len() == 1 && names[0].eq_ignore_ascii_case("silhouette") {
                    let sil = extract_silhouette(&self.solid.0).map_err(cad_err)?;
                    let top_cam = self.part_max[2] - self.stock_top_z;
                    (vec![sil.outer().clone()], top_cam, "silhouette".to_string())
                } else {
                    let extracted =
                        extract_planar_region(&self.solid.0, &names, false).map_err(cad_err)?;
                    let top_cam = extracted.z_cad - self.stock_top_z;
                    let chains: Vec<Contour> = extracted
                        .polygons
                        .into_iter()
                        .map(|p| p.outer().clone())
                        .collect();
                    (chains, top_cam, names.join(", "))
                }
            };

        let mut depth = 0.6;
        let mut stepdown = 0.0;
        let mut top = inferred_top_cam;
        let mut closed = true;
        let mut feed = tool.tool.nominal_feed.max(100.0);
        let mut plunge_feed = tool.tool.nominal_plunge_feed.max(60.0);
        let mut rpm = tool.tool.nominal_rpm;
        let mut base_label = format!("Engrave ({target_desc})");

        if let Some(m) = opts {
            if let Some(s) = map_opt_str(m, "name")? {
                base_label = s;
            }
            if let Some(v) = map_opt_f64(m, "depth")? {
                depth = v;
            }
            if let Some(v) = map_opt_f64(m, "stepdown")? {
                stepdown = v.max(0.0);
            }
            if let Some(v) = map_opt_f64(m, "top_z")? {
                top = v - self.stock_top_z;
            }
            if let Some(b) = map_opt_bool(m, "closed")? {
                closed = b;
            }
            if let Some(v) = map_opt_f64(m, "feed")? {
                feed = v;
            }
            if let Some(v) = map_opt_f64(m, "plunge_feed")? {
                plunge_feed = v;
            }
            if let Some(v) = map_opt_f64(m, "rpm")? {
                rpm = v;
            }
        }

        for (idx, chain) in chains.into_iter().enumerate() {
            let label = if idx == 0 {
                base_label.clone()
            } else {
                format!("{base_label} #{}", idx + 1)
            };
            let id = self.alloc_op_id(label);
            self.operations.push(Operation::Engrave(EngraveOp {
                id,
                tool: tool_num,
                chain,
                closed,
                top,
                depth,
                stepdown,
                spindle_rpm: rpm,
                work_offset: 1,
                feed,
                plunge_feed,
                start: None,
            }));
        }
        Ok(())
    }
}

// =========================================================================
// Map / option parsing helpers
// =========================================================================

fn map_opt_f64(m: &Map, key: &str) -> RhaiResult<Option<f64>> {
    match m.get(key) {
        None => Ok(None),
        Some(v) if v.is_unit() => Ok(None),
        Some(v) => Ok(Some(to_f64(v.clone())?)),
    }
}

fn map_opt_str(m: &Map, key: &str) -> RhaiResult<Option<String>> {
    match m.get(key) {
        None => Ok(None),
        Some(v) if v.is_unit() => Ok(None),
        Some(v) => v
            .clone()
            .into_string()
            .map(Some)
            .map_err(|_| cad_err(format!("option '{key}' must be a string"))),
    }
}

fn map_opt_bool(m: &Map, key: &str) -> RhaiResult<Option<bool>> {
    match m.get(key) {
        None => Ok(None),
        Some(v) if v.is_unit() => Ok(None),
        Some(v) => v
            .as_bool()
            .map(Some)
            .map_err(|_| cad_err(format!("option '{key}' must be a boolean"))),
    }
}

fn parse_side(s: &str) -> RhaiResult<Side> {
    match s.to_lowercase().as_str() {
        "outside" | "out" => Ok(Side::Outside),
        "inside" | "in" => Ok(Side::Inside),
        "on" | "center" | "centre" => Ok(Side::On),
        other => Err(cad_err(format!(
            "unknown side '{other}' (expected \"outside\", \"inside\", or \"on\")"
        ))),
    }
}

fn parse_plunge(val: &Dynamic, tool_radius: f64) -> RhaiResult<Plunge> {
    if let Ok(s) = val.clone().into_string() {
        return match s.to_lowercase().as_str() {
            "straight" | "plunge" => Ok(Plunge::Straight),
            "ramp" => Ok(Plunge::Ramp { angle_deg: 3.0 }),
            "helix" | "helical" => Ok(Plunge::Helix {
                radius: (tool_radius * 0.45).max(0.5),
                pitch: 1.0,
            }),
            "zigzag" => Ok(Plunge::ZigZag {
                length: (tool_radius * 2.0).max(2.0),
                angle_deg: 3.0,
            }),
            other => Err(cad_err(format!(
                "unknown plunge style '{other}' (expected \"straight\", \"ramp\", \"helix\", or \"zigzag\")"
            ))),
        };
    }
    if let Some(m) = val.clone().try_cast::<Map>() {
        let kind = map_opt_str(&m, "kind")?
            .unwrap_or_else(|| "helix".into())
            .to_lowercase();
        return match kind.as_str() {
            "straight" => Ok(Plunge::Straight),
            "ramp" => Ok(Plunge::Ramp {
                angle_deg: map_opt_f64(&m, "angle")?.unwrap_or(3.0),
            }),
            "helix" => Ok(Plunge::Helix {
                radius: map_opt_f64(&m, "radius")?.unwrap_or((tool_radius * 0.45).max(0.5)),
                pitch: map_opt_f64(&m, "pitch")?.unwrap_or(1.0),
            }),
            "zigzag" => Ok(Plunge::ZigZag {
                length: map_opt_f64(&m, "length")?.unwrap_or((tool_radius * 2.0).max(2.0)),
                angle_deg: map_opt_f64(&m, "angle")?.unwrap_or(3.0),
            }),
            other => Err(cad_err(format!("unknown plunge kind '{other}'"))),
        };
    }
    Err(cad_err("plunge must be a string or map"))
}

fn parse_lead(val: &Dynamic) -> RhaiResult<Lead> {
    if let Ok(s) = val.clone().into_string() {
        return match s.to_lowercase().as_str() {
            "none" | "off" => Ok(Lead::None),
            other => Err(cad_err(format!(
                "unknown lead '{other}' (pass a radius number, \"none\", or a map)"
            ))),
        };
    }
    if let Ok(b) = val.as_bool() {
        return Ok(if b {
            Lead::Arc { radius: 2.0 }
        } else {
            Lead::None
        });
    }
    if let Ok(r) = to_f64(val.clone()) {
        return Ok(if r <= 0.0 {
            Lead::None
        } else {
            Lead::Arc { radius: r }
        });
    }
    if let Some(m) = val.clone().try_cast::<Map>() {
        if let Some(r) = map_opt_f64(&m, "radius")? {
            return Ok(if r > 0.0 {
                Lead::Arc { radius: r }
            } else {
                Lead::None
            });
        }
        if let Some(l) = map_opt_f64(&m, "length")? {
            return Ok(if l > 0.0 {
                Lead::Linear { length: l }
            } else {
                Lead::None
            });
        }
    }
    Err(cad_err(
        "lead_in/lead_out must be a number, \"none\", or map",
    ))
}

pub fn parse_post_kind(name: &str) -> RhaiResult<PostKind> {
    match name.trim().to_lowercase().as_str() {
        "grbl" => Ok(PostKind::Grbl),
        "fluidnc" | "fluid_nc" => Ok(PostKind::FluidNc),
        "grblhal" | "grbl_hal" => Ok(PostKind::GrblHal),
        "linuxcnc" | "linux_cnc" => Ok(PostKind::LinuxCnc),
        "fanuc" => Ok(PostKind::Fanuc),
        "haas" => Ok(PostKind::Haas),
        "okuma" => Ok(PostKind::Okuma),
        other => Err(cad_err(format!(
            "unknown post-processor '{other}' (expected grbl, fluidnc, grblhal, linuxcnc, fanuc, haas, or okuma)"
        ))),
    }
}

pub fn post_kind_id(pk: PostKind) -> &'static str {
    match pk {
        PostKind::Grbl => "grbl",
        PostKind::FluidNc => "fluidnc",
        PostKind::GrblHal => "grblhal",
        PostKind::LinuxCnc => "linuxcnc",
        PostKind::Fanuc => "fanuc",
        PostKind::Haas => "haas",
        PostKind::Okuma => "okuma",
    }
}

pub fn tool_to_sim_profile(tool: &Tool) -> ToolProfile {
    let radius = tool.radius();
    let shape = match tool.kind {
        ToolKind::EndMill | ToolKind::FaceMill | ToolKind::ThreadMill { .. } => ProfileShape::Flat,
        ToolKind::BallMill => ProfileShape::Ball,
        ToolKind::BullNose { corner_radius } => ProfileShape::BullNose { corner_radius },
        ToolKind::ChamferMill {
            included_angle_deg,
            tip_diameter,
        } => ProfileShape::Cone {
            half_angle_rad: (included_angle_deg * 0.5).to_radians(),
            flat_radius: tip_diameter * 0.5,
        },
        ToolKind::Drill { point_angle_deg } => ProfileShape::Cone {
            half_angle_rad: (point_angle_deg * 0.5).to_radians(),
            flat_radius: 0.0,
        },
        ToolKind::VBit {
            included_angle_deg,
            tip_radius,
        } => ProfileShape::VTip {
            half_angle_rad: (included_angle_deg * 0.5).to_radians(),
            tip_radius,
        },
    };
    ToolProfile { radius, shape }
}

// =========================================================================
// Serializable CAM build results, playback timeline & live WASM player
// =========================================================================

#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct CamToolViz {
    pub number: u32,
    pub diameter: f64,
    pub flute_length: f64,
    pub length: f64,
    pub kind_label: String,
    /// `"flat" | "ball" | "bull" | "cone" | "vtip"`
    pub profile_kind: String,
    pub param_a: f64,
    pub param_b: f64,
}

impl CamToolViz {
    pub fn from_tool(t: &Tool) -> Self {
        let (profile_kind, param_a, param_b) = match t.kind {
            ToolKind::EndMill | ToolKind::FaceMill | ToolKind::ThreadMill { .. } => {
                ("flat".into(), 0.0, 0.0)
            }
            ToolKind::BallMill => ("ball".into(), t.radius(), 0.0),
            ToolKind::BullNose { corner_radius } => ("bull".into(), corner_radius, 0.0),
            ToolKind::ChamferMill {
                included_angle_deg,
                tip_diameter,
            } => ("cone".into(), included_angle_deg, tip_diameter * 0.5),
            ToolKind::Drill { point_angle_deg } => ("cone".into(), point_angle_deg, 0.0),
            ToolKind::VBit {
                included_angle_deg,
                tip_radius,
            } => ("vtip".into(), included_angle_deg, tip_radius),
        };
        Self {
            number: t.number,
            diameter: t.diameter,
            flute_length: t.flute_len(),
            length: t.length,
            kind_label: t.kind.to_string(),
            profile_kind,
            param_a,
            param_b,
        }
    }

    pub fn to_sim_profile(&self) -> ToolProfile {
        let radius = self.diameter * 0.5;
        let shape = match self.profile_kind.as_str() {
            "ball" => ProfileShape::Ball,
            "bull" => ProfileShape::BullNose {
                corner_radius: self.param_a,
            },
            "cone" => ProfileShape::Cone {
                half_angle_rad: (self.param_a * 0.5).to_radians(),
                flat_radius: self.param_b,
            },
            "vtip" => ProfileShape::VTip {
                half_angle_rad: (self.param_a * 0.5).to_radians(),
                tip_radius: self.param_b,
            },
            _ => ProfileShape::Flat,
        };
        ToolProfile { radius, shape }
    }
}

#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct CamOpSummary {
    pub id: u32,
    pub label: String,
    pub tool_number: u32,
}

/// MoveKind encoded as u8 for compact serialization & TypedArray transfer.
/// 0 = Rapid/Link, 1 = Plunge, 2 = LeadIn, 3 = Cutting, 4 = Retract, 5 = Traverse
pub fn move_kind_code(k: MoveKind) -> u8 {
    match k {
        MoveKind::Link => 0,
        MoveKind::Plunge => 1,
        MoveKind::LeadIn => 2,
        MoveKind::Cutting => 3,
        MoveKind::Retract => 4,
        MoveKind::Traverse => 5,
    }
}

#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct SimSegment {
    /// Start point in CAD coordinates (mm).
    pub p0: [f32; 3],
    /// End point in CAD coordinates (mm).
    pub p1: [f32; 3],
    pub kind: u8,
    pub tool_num: u32,
    pub op_id: u32,
    pub feed: f32,
    /// Cumulative machining time at `p1`, in seconds.
    pub end_time_s: f32,
    /// True if this segment removes material in `Heightfield`.
    pub is_cutting: bool,
}

#[derive(Clone, Debug, Default, Serialize, Deserialize)]
pub struct StockMeshBuf {
    pub positions: Vec<f32>,
    pub normals: Vec<f32>,
    pub indices: Vec<u32>,
}

impl StockMeshBuf {
    pub fn from_surface_mesh(mesh: SurfaceMesh, z_shift_cad: f32) -> Self {
        let mut positions = Vec::with_capacity(mesh.positions.len() * 3);
        let mut normals = Vec::with_capacity(mesh.normals.len() * 3);
        for p in mesh.positions {
            positions.push(p[0]);
            positions.push(p[1]);
            positions.push(p[2] + z_shift_cad);
        }
        for n in mesh.normals {
            normals.push(n[0]);
            normals.push(n[1]);
            normals.push(n[2]);
        }
        Self {
            positions,
            normals,
            indices: mesh.indices,
        }
    }
}

#[derive(Clone, Debug, Default, Serialize, Deserialize)]
pub struct CamStats {
    pub total_time_s: f64,
    pub removed_volume: f64,
    pub segment_count: usize,
    pub op_count: usize,
    pub tool_count: usize,
    pub collision_count: usize,
    pub gouge_count: usize,
    pub gcode_lines: usize,
}

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct CamSetupInfo {
    pub index: usize,
    pub name: String,
    pub op_count: usize,
    pub default_post: String,
}

#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct CamTimelinePayload {
    pub stock_min_cad: [f64; 3],
    pub stock_max_cad: [f64; 3],
    pub stock_top_z: f64,
    pub sim_resolution: f64,
    pub tools: Vec<CamToolViz>,
    pub ops: Vec<CamOpSummary>,
    pub segments: Vec<SimSegment>,
}

#[derive(Clone, Debug)]
pub struct CamBuildOutput {
    pub ok: bool,
    pub diagnostics: Vec<Diagnostic>,
    pub setup_index: usize,
    pub setup_name: String,
    pub setups: Vec<CamSetupInfo>,
    pub post_kind: PostKind,
    pub gcode: String,
    pub backplot_positions: Vec<f32>,
    pub backplot_kinds: Vec<u8>,
    pub final_stock: StockMeshBuf,
    /// Tessellated `job.solid` in this setup's exact fixtured orientation for the CAM Ghost overlay.
    pub ghost_mesh: Option<PartMesh>,
    pub timeline: CamTimelinePayload,
    pub stats: CamStats,
    /// Cached CL-data & machine for instant re-posting when user switches post dialect.
    pub cached_program: Option<CamCachedPost>,
}

#[derive(Clone, Debug)]
pub struct CamCachedPost {
    pub program_wcs: Program,
    pub machine: Machine,
    pub job_name: String,
}

impl CamCachedPost {
    pub fn post(&self, kind: PostKind) -> Result<String, String> {
        let opts = PostOptions {
            work_offset: WorkOffset::G54,
            precision: 3,
            program_name: Some(self.job_name.clone()),
        };
        kind.post(&self.program_wcs, &self.machine, &opts)
            .map_err(|e| format!("post-processor error: {e}"))
    }
}

fn default_machine(stock_min: [f64; 3], stock_max: [f64; 3], safe_z: f64) -> Machine {
    let span_x = (stock_max[0] - stock_min[0]).abs();
    let span_y = (stock_max[1] - stock_min[1]).abs();
    let span_z = (stock_max[2] - stock_min[2]).abs();
    let env_x = (span_x * 4.0).max(600.0);
    let env_y = (span_y * 4.0).max(600.0);
    let env_z = (span_z * 4.0 + safe_z * 2.0 + 100.0).max(250.0);
    Machine {
        name: "CodeCAD 3-Axis Mill".into(),
        rapid_rate: 5000.0,
        max_spindle_rpm: 24000.0,
        max_feed: 4000.0,
        envelope: Envelope::new(
            Point3::new(-env_x, -env_y, -env_z),
            Point3::new(env_x, env_y, env_z),
        ),
        safe_z,
        tool_change_pos: None,
    }
}

/// Auto-size heightfield cell resolution so simulation stays crisp and interactive (~15k–25k cells).
fn choose_sim_resolution(job: &CadCamJob) -> f64 {
    if let Some(r) = job.sim_resolution {
        return r.clamp(0.15, 2.5);
    }
    let sx = (job.stock_max_cad[0] - job.stock_min_cad[0]).max(1.0);
    let sy = (job.stock_max_cad[1] - job.stock_min_cad[1]).max(1.0);
    let area = sx * sy;
    // Target ~20,000 cells for fast 60fps WASM solid meshing while keeping <= 0.6mm detail.
    let target = (area / 20_000.0).sqrt();
    target.clamp(0.35, 1.0)
}

fn flatten_program_to_segments(
    program: &Program,
    stock_top_z: f64,
    rapid_rate: f64,
    default_tool_num: u32,
) -> (Vec<SimSegment>, Vec<f32>, Vec<u8>, f64) {
    let mut segments: Vec<SimSegment> = Vec::new();
    let mut backplot_positions: Vec<f32> = Vec::new();
    let mut backplot_kinds: Vec<u8> = Vec::new();

    let mut cur: Option<Point3> = None;
    let mut cur_tool = default_tool_num;
    let mut time_s = 0.0_f64;

    let mut push_seg =
        |a: Point3, b: Point3, kind: u8, tool_num: u32, op_id: u32, feed: f64, is_cutting: bool| {
            let dx = b.x - a.x;
            let dy = b.y - a.y;
            let dz = b.z - a.z;
            let dist = (dx * dx + dy * dy + dz * dz).sqrt();
            if dist <= 1e-7 {
                return;
            }
            let rate_mm_s = (feed.max(1.0)) / 60.0;
            time_s += dist / rate_mm_s;

            let p0 = [a.x as f32, a.y as f32, (a.z + stock_top_z) as f32];
            let p1 = [b.x as f32, b.y as f32, (b.z + stock_top_z) as f32];
            segments.push(SimSegment {
                p0,
                p1,
                kind,
                tool_num,
                op_id,
                feed: feed as f32,
                end_time_s: time_s as f32,
                is_cutting,
            });
            backplot_positions.extend_from_slice(&p0);
            backplot_positions.extend_from_slice(&p1);
            backplot_kinds.push(kind);
        };

    for step in program.steps() {
        match step {
            Step::ToolChange { tool } => {
                cur_tool = *tool;
            }
            Step::Rapid { to, tag } => {
                if let Some(a) = cur {
                    push_seg(
                        a,
                        *to,
                        move_kind_code(tag.kind),
                        cur_tool,
                        tag.op_id,
                        rapid_rate,
                        false,
                    );
                }
                cur = Some(*to);
            }
            Step::Linear { to, feed, tag } => {
                if let Some(a) = cur {
                    push_seg(
                        a,
                        *to,
                        move_kind_code(tag.kind),
                        cur_tool,
                        tag.op_id,
                        *feed,
                        true,
                    );
                }
                cur = Some(*to);
            }
            Step::Arc {
                end,
                center,
                dir,
                feed,
                tag,
            } => {
                if let Some(a) = cur {
                    let r = (a.x - center.x).hypot(a.y - center.y);
                    let a0 = (a.y - center.y).atan2(a.x - center.x);
                    let a1 = (end.y - center.y).atan2(end.x - center.x);
                    let ccw = matches!(dir, ArcDir::Ccw);
                    let xy = Arc::new(Point::new(center.x, center.y), r, a0, a1, ccw).flatten(0.15);
                    let n = xy.len().max(2);
                    let mut prev = a;
                    for (i, pt) in xy.iter().enumerate().skip(1) {
                        let t = i as f64 / (n - 1) as f64;
                        let next = Point3::new(pt.x, pt.y, a.z + (end.z - a.z) * t);
                        push_seg(
                            prev,
                            next,
                            move_kind_code(tag.kind),
                            cur_tool,
                            tag.op_id,
                            *feed,
                            true,
                        );
                        prev = next;
                    }
                }
                cur = Some(*end);
            }
            Step::Drill(cycle) => {
                let op_id = cycle.tag.op_id;
                for &[x, y] in &cycle.points {
                    let top_r = Point3::new(x, y, cycle.retract);
                    if let Some(a) = cur {
                        push_seg(
                            a,
                            top_r,
                            move_kind_code(MoveKind::Link),
                            cur_tool,
                            op_id,
                            rapid_rate,
                            false,
                        );
                    }
                    let mut z_cur = cycle.z_top;
                    if (cycle.retract - cycle.z_top).abs() > 1e-6 {
                        push_seg(
                            top_r,
                            Point3::new(x, y, cycle.z_top),
                            move_kind_code(MoveKind::Link),
                            cur_tool,
                            op_id,
                            rapid_rate,
                            false,
                        );
                    }
                    let peck = cycle.peck.unwrap_or(f64::INFINITY);
                    while z_cur > cycle.depth + 1e-6 {
                        let next_z = (z_cur - peck).max(cycle.depth);
                        push_seg(
                            Point3::new(x, y, z_cur),
                            Point3::new(x, y, next_z),
                            move_kind_code(MoveKind::Plunge),
                            cur_tool,
                            op_id,
                            cycle.feed,
                            true,
                        );
                        push_seg(
                            Point3::new(x, y, next_z),
                            top_r,
                            move_kind_code(MoveKind::Retract),
                            cur_tool,
                            op_id,
                            rapid_rate,
                            false,
                        );
                        if next_z > cycle.depth + 1e-6 {
                            let rapid_back = (next_z + 0.5).min(cycle.z_top);
                            push_seg(
                                top_r,
                                Point3::new(x, y, rapid_back),
                                move_kind_code(MoveKind::Link),
                                cur_tool,
                                op_id,
                                rapid_rate,
                                false,
                            );
                        }
                        z_cur = next_z;
                    }
                    cur = Some(top_r);
                }
            }
            _ => {}
        }
    }

    (segments, backplot_positions, backplot_kinds, time_s)
}

/// Compile a `CadCamJob`: generate CL-data, run collision & target-part gouge verification,
/// produce the final solid stock mesh + playback timeline, and post G-code.
pub fn compile_cam_job(job: &CadCamJob, post_override: Option<PostKind>) -> CamBuildOutput {
    let post_kind = post_override.unwrap_or(job.default_post);
    let mut diagnostics: Vec<Diagnostic> = Vec::new();

    if job.operations.is_empty() {
        diagnostics.push(Diagnostic {
            line: 1,
            col: 1,
            severity: "warning".into(),
            message: "CAM job has no operations yet".into(),
        });
    }

    let stock_x_off = ((job.stock_max_cad[0] - job.part_max[0]).max(0.0))
        .max((job.part_min[0] - job.stock_min_cad[0]).max(0.0));
    let stock_y_off = ((job.stock_max_cad[1] - job.part_max[1]).max(0.0))
        .max((job.part_min[1] - job.stock_min_cad[1]).max(0.0));
    let thickness = (job.stock_max_cad[2] - job.stock_min_cad[2]).max(1.0);

    let tool_change_z = job.heights.clearance + 15.0;
    let setup = Setup {
        name: job.name.clone(),
        heights: job.heights,
        stock: Stock::BoundingBox {
            x_offset: stock_x_off,
            y_offset: stock_y_off,
            top: 0.0,
            thickness,
        },
        tools: job.tools.clone(),
        operations: job.operations.clone(),
        extra_origins: Vec::new(),
        origin: [job.origin_xy[0], job.origin_xy[1], 0.0],
        origin_index: 1,
        tool_change_height: Some(tool_change_z),
    };
    let doc = Document::new(setup);

    let stock_xy = Some((
        [job.stock_min_cad[0], job.stock_min_cad[1]],
        [job.stock_max_cad[0], job.stock_max_cad[1]],
    ));
    let cancel = CancelToken::new();
    let (program, tp_diags) = build_job(
        &doc,
        job.spindle_rpm,
        SpindleDir::Cw,
        stock_xy,
        tool_change_z,
        &cancel,
    );

    let op_name_map: HashMap<u32, String> = job.op_labels.iter().cloned().collect();
    for d in tp_diags {
        let severity = match d.severity {
            Severity::Error => "error",
            Severity::Warning => "warning",
            Severity::Info => "info",
        };
        let prefix =
            d.op.and_then(|id| op_name_map.get(&id))
                .map(|n| format!("[{n}] "))
                .unwrap_or_default();
        diagnostics.push(Diagnostic {
            line: 1,
            col: 1,
            severity: severity.into(),
            message: format!("{prefix}{}", d.message),
        });
    }

    let stock_min_cam = [
        job.stock_min_cad[0],
        job.stock_min_cad[1],
        job.stock_min_cad[2] - job.stock_top_z,
    ];
    let stock_max_cam = [job.stock_max_cad[0], job.stock_max_cad[1], 0.0];
    let sim_resolution = choose_sim_resolution(job);

    let sim_tools: Vec<SimTool> = job
        .tools
        .iter()
        .map(|t| SimTool {
            number: t.number,
            profile: tool_to_sim_profile(t),
        })
        .collect();
    let default_radius = job.tools.first().map(|t| t.radius()).unwrap_or(3.0);
    let sim_opts = SimOptions {
        resolution: sim_resolution,
        tool_radius: default_radius,
    };

    let sim_res = cam_sim::simulate(
        &program,
        stock_min_cam,
        stock_max_cam,
        &sim_opts,
        &sim_tools,
    );
    let collision_count = sim_res.collisions.len();
    for c in &sim_res.collisions {
        diagnostics.push(Diagnostic {
            line: 1,
            col: 1,
            severity: "error".into(),
            message: format!("[Sim Collision] {}", c.message),
        });
    }

    // Verify simulated stock against the exact springrep target part heightfield!
    let mut gouge_count = 0usize;
    if let Ok(target_hf) = rasterize_target_heightfield(
        &job.solid.0,
        [stock_min_cam[0], stock_min_cam[1]],
        [stock_max_cam[0], stock_max_cam[1]],
        sim_resolution,
        job.stock_top_z,
        stock_min_cam[2],
    ) {
        if let Some(gouge) = cam_sim::check_gouge(&sim_res.field, &target_hf, 0.15) {
            gouge_count += 1;
            diagnostics.push(Diagnostic {
                line: 1,
                col: 1,
                severity: "warning".into(),
                message: format!("[Sim Verification] {}", gouge.message),
            });
        }
    }

    let final_mesh = sim_res.field.to_solid_mesh(stock_min_cam[2]);
    let final_stock = StockMeshBuf::from_surface_mesh(final_mesh, job.stock_top_z as f32);

    // Tessellate this setup's own fixtured `job.solid` so the Ghost overlay always matches
    // the active setup even for rotated or separate-part multi-setup jobs!
    let ghost_item = SceneItem {
        name: job.name.clone(),
        color: "#5b9bd5".into(),
        solid: job.solid.clone(),
    };
    let mut ignored_faces = BTreeSet::new();
    let ghost_mesh = tessellate_item(&ghost_item, 1.0, &mut ignored_faces).ok();

    let machine = default_machine(stock_min_cam, stock_max_cam, tool_change_z);
    let program_wcs = program.translated([-job.origin_xy[0], -job.origin_xy[1], 0.0]);
    let cached = CamCachedPost {
        program_wcs,
        machine: machine.clone(),
        job_name: job.name.clone(),
    };

    let gcode = match cached.post(post_kind) {
        Ok(gc) => gc,
        Err(err) => {
            diagnostics.push(Diagnostic {
                line: 1,
                col: 1,
                severity: "error".into(),
                message: err,
            });
            String::new()
        }
    };

    let default_tool_num = job.tools.first().map(|t| t.number).unwrap_or(1);
    let (segments, backplot_positions, backplot_kinds, total_time_s) = flatten_program_to_segments(
        &program,
        job.stock_top_z,
        machine.rapid_rate,
        default_tool_num,
    );

    let tools_viz: Vec<CamToolViz> = job.tools.iter().map(CamToolViz::from_tool).collect();
    let ops_summary: Vec<CamOpSummary> = job
        .operations
        .iter()
        .map(|op| CamOpSummary {
            id: op.id(),
            label: op_name_map
                .get(&op.id())
                .cloned()
                .unwrap_or_else(|| format!("Op {}", op.id() + 1)),
            tool_number: op.tool(),
        })
        .collect();

    let gcode_lines = gcode.lines().count();
    let has_errors = diagnostics.iter().any(|d| d.severity == "error");

    let stats = CamStats {
        total_time_s,
        removed_volume: sim_res.removed_volume,
        segment_count: segments.len(),
        op_count: ops_summary.len(),
        tool_count: tools_viz.len(),
        collision_count,
        gouge_count,
        gcode_lines,
    };

    let timeline = CamTimelinePayload {
        stock_min_cad: job.stock_min_cad,
        stock_max_cad: job.stock_max_cad,
        stock_top_z: job.stock_top_z,
        sim_resolution,
        tools: tools_viz,
        ops: ops_summary,
        segments,
    };

    CamBuildOutput {
        ok: !has_errors,
        diagnostics,
        setup_index: 0,
        setup_name: job.name.clone(),
        setups: Vec::new(),
        post_kind,
        gcode,
        backplot_positions,
        backplot_kinds,
        final_stock,
        ghost_mesh,
        timeline,
        stats,
        cached_program: Some(cached),
    }
}

// =========================================================================
// Live incremental subtractive simulation player (runs in cad-web WASM!)
// =========================================================================

pub struct CamSimPlayer {
    timeline: CamTimelinePayload,
    tool_profiles: HashMap<u32, ToolProfile>,
    default_profile: ToolProfile,
    field: Heightfield,
    floor_cam_z: f64,
    /// Number of complete segments already applied to `field`.
    applied_segments: usize,
    /// Current playback cursor time in seconds.
    current_time_s: f64,
}

#[derive(Clone, Debug)]
pub struct SimFrameState {
    pub time_s: f64,
    pub total_time_s: f64,
    pub tool_pos: [f32; 3],
    pub tool_num: u32,
    pub op_id: u32,
    pub segment_idx: usize,
    pub mesh_dirty: bool,
}

impl CamSimPlayer {
    pub fn new(timeline: CamTimelinePayload) -> Self {
        let mut tool_profiles = HashMap::new();
        for t in &timeline.tools {
            tool_profiles.insert(t.number, t.to_sim_profile());
        }
        let default_profile = timeline
            .tools
            .first()
            .map(CamToolViz::to_sim_profile)
            .unwrap_or_else(|| ToolProfile::flat(3.0));

        let floor_cam_z = timeline.stock_min_cad[2] - timeline.stock_top_z;
        let field = Heightfield::new(
            [timeline.stock_min_cad[0], timeline.stock_min_cad[1]],
            [timeline.stock_max_cad[0], timeline.stock_max_cad[1]],
            timeline.sim_resolution,
            0.0,
        );

        Self {
            timeline,
            tool_profiles,
            default_profile,
            field,
            floor_cam_z,
            applied_segments: 0,
            current_time_s: 0.0,
        }
    }

    pub fn total_time_s(&self) -> f64 {
        self.timeline
            .segments
            .last()
            .map(|s| s.end_time_s as f64)
            .unwrap_or(0.0)
    }

    pub fn current_time_s(&self) -> f64 {
        self.current_time_s
    }

    pub fn reset(&mut self) {
        self.field = Heightfield::new(
            [
                self.timeline.stock_min_cad[0],
                self.timeline.stock_min_cad[1],
            ],
            [
                self.timeline.stock_max_cad[0],
                self.timeline.stock_max_cad[1],
            ],
            self.timeline.sim_resolution,
            0.0,
        );
        self.applied_segments = 0;
        self.current_time_s = 0.0;
    }

    fn apply_segment(&mut self, seg_idx: usize, frac: f64) -> bool {
        let seg = &self.timeline.segments[seg_idx];
        if !seg.is_cutting {
            return false;
        }
        let profile = self
            .tool_profiles
            .get(&seg.tool_num)
            .copied()
            .unwrap_or(self.default_profile);
        let z0 = seg.p0[2] as f64 - self.timeline.stock_top_z;
        let z1 = seg.p1[2] as f64 - self.timeline.stock_top_z;
        let a = [seg.p0[0] as f64, seg.p0[1] as f64, z0];
        let b = [
            seg.p0[0] as f64 + (seg.p1[0] as f64 - seg.p0[0] as f64) * frac,
            seg.p0[1] as f64 + (seg.p1[1] as f64 - seg.p0[1] as f64) * frac,
            z0 + (z1 - z0) * frac,
        ];
        self.field.cut_segment_profile(a, b, &profile);
        true
    }

    /// Seek simulation to `time_s`, incrementally cutting forward (or resetting & replaying if
    /// seeking backward). Returns current tool position, active op/tool, and whether the stock
    /// mesh changed.
    pub fn seek(&mut self, time_s: f64) -> SimFrameState {
        let total = self.total_time_s();
        let t = time_s.clamp(0.0, total);
        let mut mesh_dirty = false;

        if t < self.current_time_s - 1e-6 {
            self.reset();
            mesh_dirty = true;
        }
        self.current_time_s = t;

        if self.timeline.segments.is_empty() {
            return SimFrameState {
                time_s: 0.0,
                total_time_s: 0.0,
                tool_pos: [
                    0.5 * (self.timeline.stock_min_cad[0] + self.timeline.stock_max_cad[0]) as f32,
                    0.5 * (self.timeline.stock_min_cad[1] + self.timeline.stock_max_cad[1]) as f32,
                    (self.timeline.stock_top_z + 10.0) as f32,
                ],
                tool_num: self.timeline.tools.first().map(|x| x.number).unwrap_or(1),
                op_id: 0,
                segment_idx: 0,
                mesh_dirty,
            };
        }

        // Binary search for the active segment whose `end_time_s >= t`.
        let seg_len = self.timeline.segments.len();
        let idx = self
            .timeline
            .segments
            .partition_point(|s| (s.end_time_s as f64) < t)
            .min(seg_len - 1);

        // Apply all newly completed segments strictly before `idx` (or including `idx` if at end).
        let target_complete = if t >= total - 1e-6 { seg_len } else { idx };
        while self.applied_segments < target_complete {
            if self.apply_segment(self.applied_segments, 1.0) {
                mesh_dirty = true;
            }
            self.applied_segments += 1;
        }

        let seg_start_t = if idx == 0 {
            0.0
        } else {
            self.timeline.segments[idx - 1].end_time_s as f64
        };
        let (p0, p1, seg_end_t, tool_num, op_id) = {
            let seg = &self.timeline.segments[idx];
            (
                seg.p0,
                seg.p1,
                seg.end_time_s as f64,
                seg.tool_num,
                seg.op_id,
            )
        };
        let seg_dur = (seg_end_t - seg_start_t).max(1e-9);
        let frac = ((t - seg_start_t) / seg_dur).clamp(0.0, 1.0);

        // Apply the partial cut along the active segment (idempotent in min-heightfield).
        if frac > 0.0 && self.applied_segments <= idx && self.apply_segment(idx, frac) {
            mesh_dirty = true;
        }

        let f32_frac = frac as f32;
        let tool_pos = [
            p0[0] + (p1[0] - p0[0]) * f32_frac,
            p0[1] + (p1[1] - p0[1]) * f32_frac,
            p0[2] + (p1[2] - p0[2]) * f32_frac,
        ];

        SimFrameState {
            time_s: t,
            total_time_s: total,
            tool_pos,
            tool_num,
            op_id,
            segment_idx: idx,
            mesh_dirty,
        }
    }

    /// Generate the current solid machined stock mesh in CAD coordinates.
    pub fn build_stock_mesh(&self) -> StockMeshBuf {
        let mesh = self.field.to_solid_mesh(self.floor_cam_z);
        StockMeshBuf::from_surface_mesh(mesh, self.timeline.stock_top_z as f32)
    }

    pub fn op_label(&self, op_id: u32) -> &str {
        self.timeline
            .ops
            .iter()
            .find(|o| o.id == op_id)
            .map(|o| o.label.as_str())
            .unwrap_or("Setup")
    }
}

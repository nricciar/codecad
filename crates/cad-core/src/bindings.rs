use std::{
    cell::RefCell,
    collections::HashMap,
    f64::consts::{PI, TAU},
    rc::Rc,
    sync::Arc,
};

use rhai::{Array, Dynamic, Engine, Map, exported_module, plugin::*};
use springrep::{
    blend, boolean, check, distance,
    edit::{self, Affine, Wall},
    loft::{self, Section},
    math::{Frame, Transform, Vec2, Vec3},
    measure, pick, primitive,
    profile::{NamedSegment, PointsInterp, Profile, Segment},
    sweep::{self, Helix, Leg},
    topo::FaceId,
};

use crate::{
    cam::{CadCamJob, CadCamTool},
    tool_lib::{ToolLibraryEntry, default_tool_library, lookup_tool},
    types::{
        CadFrame, CadLeg, CadProfile, CadSection, CadSketch, CadSolid, CadVec2, CadVec3,
        RhaiResult, SceneItem, cad_err, to_f64, to_face_pairs, to_string_list, to_usize, to_vec2,
        to_vec3,
    },
};

fn resolve_faces(solid: &CadSolid, names: Dynamic) -> RhaiResult<Vec<FaceId>> {
    let list = to_string_list(names)?;
    let mut ids = Vec::new();
    for name in list {
        let matched = pick::faces_named(&solid.0, &name);
        if matched.is_empty() {
            return Err(cad_err(format!("no face named '{name}'")));
        }
        for id in matched {
            if !ids.contains(&id) {
                ids.push(id);
            }
        }
    }
    Ok(ids)
}

#[export_module]
mod math_mod {
    /// Convert degrees to radians.
    #[rhai_fn(return_raw)]
    pub fn deg(degrees: Dynamic) -> RhaiResult<f64> {
        Ok(to_f64(degrees)?.to_radians())
    }

    /// Convert radians to degrees.
    #[rhai_fn(return_raw)]
    pub fn rad(radians: Dynamic) -> RhaiResult<f64> {
        Ok(to_f64(radians)?.to_degrees())
    }

    /// Create a 2D vector `(x, y)`.
    #[rhai_fn(return_raw)]
    pub fn vec2(x: Dynamic, y: Dynamic) -> RhaiResult<CadVec2> {
        Ok(CadVec2(Vec2::new(to_f64(x)?, to_f64(y)?)))
    }

    /// Create a 3D point or vector `(x, y, z)`.
    #[rhai_fn(return_raw)]
    pub fn vec3(x: Dynamic, y: Dynamic, z: Dynamic) -> RhaiResult<CadVec3> {
        Ok(CadVec3(Vec3::new(to_f64(x)?, to_f64(y)?, to_f64(z)?)))
    }

    #[rhai_fn(get = "x")]
    pub fn vec2_x(v: &mut CadVec2) -> f64 {
        v.0.x
    }
    #[rhai_fn(get = "y")]
    pub fn vec2_y(v: &mut CadVec2) -> f64 {
        v.0.y
    }
    #[rhai_fn(get = "x")]
    pub fn vec3_x(v: &mut CadVec3) -> f64 {
        v.0.x
    }
    #[rhai_fn(get = "y")]
    pub fn vec3_y(v: &mut CadVec3) -> f64 {
        v.0.y
    }
    #[rhai_fn(get = "z")]
    pub fn vec3_z(v: &mut CadVec3) -> f64 {
        v.0.z
    }

    /// Add two 2D vectors.
    #[rhai_fn(name = "+")]
    pub fn add_v2(a: CadVec2, b: CadVec2) -> CadVec2 {
        CadVec2(a.0 + b.0)
    }
    /// Subtract two 2D vectors.
    #[rhai_fn(name = "-")]
    pub fn sub_v2(a: CadVec2, b: CadVec2) -> CadVec2 {
        CadVec2(a.0 - b.0)
    }
    /// Scale a 2D vector.
    #[rhai_fn(name = "*", return_raw)]
    pub fn mul_v2(a: CadVec2, s: Dynamic) -> RhaiResult<CadVec2> {
        Ok(CadVec2(a.0 * to_f64(s)?))
    }

    /// Add two 3D vectors.
    #[rhai_fn(name = "+")]
    pub fn add_v3(a: CadVec3, b: CadVec3) -> CadVec3 {
        CadVec3(a.0 + b.0)
    }
    /// Subtract two 3D vectors.
    #[rhai_fn(name = "-")]
    pub fn sub_v3(a: CadVec3, b: CadVec3) -> CadVec3 {
        CadVec3(a.0 - b.0)
    }
    /// Scale a 3D vector.
    #[rhai_fn(name = "*", return_raw)]
    pub fn mul_v3(a: CadVec3, s: Dynamic) -> RhaiResult<CadVec3> {
        Ok(CadVec3(a.0 * to_f64(s)?))
    }

    /// World XY plane frame at the origin (normal +Z, x-axis +X).
    pub fn xy() -> CadFrame {
        CadFrame(Frame::WORLD)
    }

    /// XZ plane frame at the origin (normal -Y, x-axis +X).
    #[rhai_fn(return_raw)]
    pub fn xz() -> RhaiResult<CadFrame> {
        Ok(CadFrame(
            Frame::new(Vec3::ZERO, Vec3::new(0.0, -1.0, 0.0), Vec3::X).map_err(cad_err)?,
        ))
    }

    /// YZ plane frame at the origin (normal +X, x-axis +Y).
    #[rhai_fn(return_raw)]
    pub fn yz() -> RhaiResult<CadFrame> {
        Ok(CadFrame(
            Frame::new(Vec3::ZERO, Vec3::X, Vec3::Y).map_err(cad_err)?,
        ))
    }

    /// Build a coordinate Frame from `origin`, `z_normal`, and `x_hint` (each vec3 or [x,y,z]).
    #[rhai_fn(return_raw)]
    pub fn frame(origin: Dynamic, z_dir: Dynamic, x_hint: Dynamic) -> RhaiResult<CadFrame> {
        let f = Frame::new(to_vec3(origin)?, to_vec3(z_dir)?, to_vec3(x_hint)?).map_err(cad_err)?;
        Ok(CadFrame(f))
    }

    /// Build a coordinate Frame from `origin` and `z_normal` with an automatic perpendicular X axis.
    #[rhai_fn(return_raw)]
    pub fn frame_axis(origin: Dynamic, z_dir: Dynamic) -> RhaiResult<CadFrame> {
        let f = Frame::from_axis(to_vec3(origin)?, to_vec3(z_dir)?).map_err(cad_err)?;
        Ok(CadFrame(f))
    }

    /// Translate a Frame in world coordinates by `(dx, dy, dz)`.
    #[rhai_fn(name = "translate", return_raw)]
    pub fn frame_translate(
        f: &mut CadFrame,
        dx: Dynamic,
        dy: Dynamic,
        dz: Dynamic,
    ) -> RhaiResult<CadFrame> {
        Ok(CadFrame(f.0.translated(Vec3::new(
            to_f64(dx)?,
            to_f64(dy)?,
            to_f64(dz)?,
        ))))
    }

    /// Offset a Frame along its own local Z normal by `dist`.
    #[rhai_fn(name = "offset", return_raw)]
    pub fn frame_offset(f: &mut CadFrame, dist: Dynamic) -> RhaiResult<CadFrame> {
        let d = to_f64(dist)?;
        Ok(CadFrame(f.0.translated(f.0.z * d)))
    }

    /// Rotate a Frame around its local X axis by `angle_deg` degrees.
    #[rhai_fn(name = "rotate_x", return_raw)]
    pub fn frame_rotate_x(f: &mut CadFrame, angle_deg: Dynamic) -> RhaiResult<CadFrame> {
        let t = Transform::rotation(f.0.origin, f.0.x, to_f64(angle_deg)?.to_radians());
        Ok(CadFrame(f.0.transformed(&t)))
    }

    /// Rotate a Frame around its local Y axis by `angle_deg` degrees.
    #[rhai_fn(name = "rotate_y", return_raw)]
    pub fn frame_rotate_y(f: &mut CadFrame, angle_deg: Dynamic) -> RhaiResult<CadFrame> {
        let t = Transform::rotation(f.0.origin, f.0.y, to_f64(angle_deg)?.to_radians());
        Ok(CadFrame(f.0.transformed(&t)))
    }

    /// Rotate a Frame around its local Z axis by `angle_deg` degrees.
    #[rhai_fn(name = "rotate_z", return_raw)]
    pub fn frame_rotate_z(f: &mut CadFrame, angle_deg: Dynamic) -> RhaiResult<CadFrame> {
        let t = Transform::rotation(f.0.origin, f.0.z, to_f64(angle_deg)?.to_radians());
        Ok(CadFrame(f.0.transformed(&t)))
    }
}

#[export_module]
mod profile_mod {
    /// Rectangle 2D profile centered at the origin with `width` and `height`.
    #[rhai_fn(return_raw)]
    pub fn rect(width: Dynamic, height: Dynamic) -> RhaiResult<CadProfile> {
        let (w, h) = (to_f64(width)?, to_f64(height)?);
        if w <= 0.0 || h <= 0.0 {
            return Err(cad_err("rect width and height must be positive"));
        }
        Ok(CadProfile(Arc::new(Profile::rect(Vec2::ZERO, w, h))))
    }

    /// Rectangle 2D profile centered at `(cx, cy)` with `width` and `height`.
    #[rhai_fn(return_raw)]
    pub fn rect_at(
        cx: Dynamic,
        cy: Dynamic,
        width: Dynamic,
        height: Dynamic,
    ) -> RhaiResult<CadProfile> {
        let (cx, cy, w, h) = (to_f64(cx)?, to_f64(cy)?, to_f64(width)?, to_f64(height)?);
        if w <= 0.0 || h <= 0.0 {
            return Err(cad_err("rect width and height must be positive"));
        }
        Ok(CadProfile(Arc::new(Profile::rect(Vec2::new(cx, cy), w, h))))
    }

    /// Rounded rectangle 2D profile centered at the origin with corner radius `r`.
    #[rhai_fn(return_raw)]
    pub fn rounded_rect(
        width: Dynamic,
        height: Dynamic,
        radius: Dynamic,
    ) -> RhaiResult<CadProfile> {
        let (w, h, r) = (to_f64(width)?, to_f64(height)?, to_f64(radius)?);
        if w <= 0.0 || h <= 0.0 {
            return Err(cad_err("rounded_rect width and height must be positive"));
        }
        if r <= 0.0 {
            return Ok(CadProfile(Arc::new(Profile::rect(Vec2::ZERO, w, h))));
        }
        let max_r = (w.min(h) * 0.5) - 1e-4;
        if r >= max_r {
            return Err(cad_err(format!(
                "rounded_rect radius ({r}) must be less than half the smaller dimension ({max_r:.3})"
            )));
        }
        let hw = w * 0.5;
        let hh = h * 0.5;
        let segs = vec![
            NamedSegment::line(Vec2::new(-hw + r, -hh), Vec2::new(hw - r, -hh), "bottom"),
            NamedSegment::arc(Vec2::new(hw - r, -hh + r), r, -PI * 0.5, PI * 0.5, "br"),
            NamedSegment::line(Vec2::new(hw, -hh + r), Vec2::new(hw, hh - r), "right"),
            NamedSegment::arc(Vec2::new(hw - r, hh - r), r, 0.0, PI * 0.5, "tr"),
            NamedSegment::line(Vec2::new(hw - r, hh), Vec2::new(-hw + r, hh), "top"),
            NamedSegment::arc(Vec2::new(-hw + r, hh - r), r, PI * 0.5, PI * 0.5, "tl"),
            NamedSegment::line(Vec2::new(-hw, hh - r), Vec2::new(-hw, -hh + r), "left"),
            NamedSegment::arc(Vec2::new(-hw + r, -hh + r), r, PI, PI * 0.5, "bl"),
        ];
        Ok(CadProfile(Arc::new(Profile::outline(segs))))
    }

    /// Create a rounded rectangle profile centered at `(cx, cy)` with corner fillet `radius`.
    #[rhai_fn(return_raw)]
    pub fn rounded_rect_at(
        cx: Dynamic,
        cy: Dynamic,
        width: Dynamic,
        height: Dynamic,
        radius: Dynamic,
    ) -> RhaiResult<CadProfile> {
        let (x, y) = (to_f64(cx)?, to_f64(cy)?);
        let (w, h, r) = (to_f64(width)?, to_f64(height)?, to_f64(radius)?);
        if w <= 0.0 || h <= 0.0 {
            return Err(cad_err("rounded_rect_at width and height must be positive"));
        }
        if r <= 0.0 {
            return Ok(CadProfile(Arc::new(Profile::rect(Vec2::new(x, y), w, h))));
        }
        let max_r = (w.min(h) * 0.5) - 1e-4;
        if r >= max_r {
            return Err(cad_err(format!(
                "rounded_rect_at radius ({r}) must be less than half the smaller dimension ({max_r:.3})"
            )));
        }
        let hw = w * 0.5;
        let hh = h * 0.5;
        let segs = vec![
            NamedSegment::line(
                Vec2::new(x - hw + r, y - hh),
                Vec2::new(x + hw - r, y - hh),
                "bottom",
            ),
            NamedSegment::arc(
                Vec2::new(x + hw - r, y - hh + r),
                r,
                -PI * 0.5,
                PI * 0.5,
                "br",
            ),
            NamedSegment::line(
                Vec2::new(x + hw, y - hh + r),
                Vec2::new(x + hw, y + hh - r),
                "right",
            ),
            NamedSegment::arc(Vec2::new(x + hw - r, y + hh - r), r, 0.0, PI * 0.5, "tr"),
            NamedSegment::line(
                Vec2::new(x + hw - r, y + hh),
                Vec2::new(x - hw + r, y + hh),
                "top",
            ),
            NamedSegment::arc(
                Vec2::new(x - hw + r, y + hh - r),
                r,
                PI * 0.5,
                PI * 0.5,
                "tl",
            ),
            NamedSegment::line(
                Vec2::new(x - hw, y + hh - r),
                Vec2::new(x - hw, y - hh + r),
                "left",
            ),
            NamedSegment::arc(Vec2::new(x - hw + r, y - hh + r), r, PI, PI * 0.5, "bl"),
        ];
        Ok(CadProfile(Arc::new(Profile::outline(segs))))
    }

    /// Circle 2D profile centered at the origin with given `diameter`.
    #[rhai_fn(return_raw)]
    pub fn circle(diameter: Dynamic) -> RhaiResult<CadProfile> {
        let d = to_f64(diameter)?;
        if d <= 0.0 {
            return Err(cad_err("circle diameter must be positive"));
        }
        Ok(CadProfile(Arc::new(Profile::circle(Vec2::ZERO, d))))
    }

    /// Circle 2D profile centered at the origin with given `radius`.
    #[rhai_fn(return_raw)]
    pub fn circle_r(radius: Dynamic) -> RhaiResult<CadProfile> {
        let r = to_f64(radius)?;
        if r <= 0.0 {
            return Err(cad_err("circle radius must be positive"));
        }
        Ok(CadProfile(Arc::new(Profile::circle(Vec2::ZERO, r * 2.0))))
    }

    /// Circle 2D profile centered at `(cx, cy)` with given `diameter`.
    #[rhai_fn(return_raw)]
    pub fn circle_at(cx: Dynamic, cy: Dynamic, diameter: Dynamic) -> RhaiResult<CadProfile> {
        let (cx, cy, d) = (to_f64(cx)?, to_f64(cy)?, to_f64(diameter)?);
        if d <= 0.0 {
            return Err(cad_err("circle diameter must be positive"));
        }
        Ok(CadProfile(Arc::new(Profile::circle(Vec2::new(cx, cy), d))))
    }

    /// Regular polygon 2D profile with `sides` vertices at circumradius `radius`.
    #[rhai_fn(return_raw)]
    pub fn regular_polygon(sides: Dynamic, radius: Dynamic) -> RhaiResult<CadProfile> {
        let n = to_usize(sides)?;
        let r = to_f64(radius)?;
        if n < 3 {
            return Err(cad_err("regular_polygon needs at least 3 sides"));
        }
        if r <= 0.0 {
            return Err(cad_err("regular_polygon radius must be positive"));
        }
        let pts: Vec<Vec2> = (0..n)
            .map(|i| {
                let a = TAU * (i as f64) / (n as f64);
                Vec2::new(r * a.cos(), r * a.sin())
            })
            .collect();
        let names_owned: Vec<String> = (0..n).map(|i| format!("s{i}")).collect();
        let names: Vec<&str> = names_owned.iter().map(String::as_str).collect();
        Ok(CadProfile(Arc::new(Profile::polygon(&pts, &names))))
    }

    /// Closed 2D polygon from an array of `[x, y]` or `vec2(x, y)` points.
    #[rhai_fn(return_raw)]
    pub fn polygon(points: Array) -> RhaiResult<CadProfile> {
        if points.len() < 3 {
            return Err(cad_err("polygon needs at least 3 points"));
        }
        let mut pts = Vec::with_capacity(points.len());
        for p in points {
            pts.push(to_vec2(p)?);
        }
        let names_owned: Vec<String> = (0..pts.len()).map(|i| format!("e{i}")).collect();
        let names: Vec<&str> = names_owned.iter().map(String::as_str).collect();
        Ok(CadProfile(Arc::new(Profile::polygon(&pts, &names))))
    }

    /// Closed smooth periodic C2 spline 2D profile through an array of `[x, y]` points.
    #[rhai_fn(return_raw)]
    pub fn spline(points: Array, name: &str) -> RhaiResult<CadProfile> {
        if points.len() < 3 {
            return Err(cad_err("spline needs at least 3 points"));
        }
        let mut pts = Vec::with_capacity(points.len());
        for p in points {
            pts.push(to_vec2(p)?);
        }
        let prof = Profile::points(&pts, PointsInterp::PeriodicSpline, name).map_err(cad_err)?;
        Ok(CadProfile(Arc::new(prof)))
    }

    /// Add an inner hole profile (e.g. a circle or rect) to a 2D Profile before extruding.
    #[rhai_fn(name = "with_hole", return_raw)]
    pub fn profile_with_hole(outer: &mut CadProfile, hole: CadProfile) -> RhaiResult<CadProfile> {
        let p = (*outer.0).clone().with_holes(hole.0.loops.clone());
        Ok(CadProfile(Arc::new(p)))
    }

    /// Start a fluent 2D `Sketch` builder (`sketch().move_to(0,0).line_to(...).close()`).
    pub fn sketch() -> CadSketch {
        CadSketch::default()
    }

    /// Move sketch pen to `(x, y)` to begin the outline.
    #[rhai_fn(name = "move_to", return_raw)]
    pub fn sketch_move_to(sk: &mut CadSketch, x: Dynamic, y: Dynamic) -> RhaiResult<CadSketch> {
        let p = Vec2::new(to_f64(x)?, to_f64(y)?);
        let mut next = sk.clone();
        next.cursor = Some(p);
        if next.start.is_none() {
            next.start = Some(p);
        }
        Ok(next)
    }

    /// Draw a straight line segment from current cursor to `(x, y)` with edge name `name`.
    #[rhai_fn(name = "line_to", return_raw)]
    pub fn sketch_line_to_named(
        sk: &mut CadSketch,
        x: Dynamic,
        y: Dynamic,
        name: &str,
    ) -> RhaiResult<CadSketch> {
        let from = sk
            .cursor
            .ok_or_else(|| cad_err("call move_to(x, y) before line_to"))?;
        let to = Vec2::new(to_f64(x)?, to_f64(y)?);
        let mut next = sk.clone();
        next.segments.push(NamedSegment::line(from, to, name));
        next.cursor = Some(to);
        next.next_index += 1;
        Ok(next)
    }

    /// Draw a straight line segment from current cursor to `(x, y)` with an automatic edge name.
    #[rhai_fn(name = "line_to", return_raw)]
    pub fn sketch_line_to(sk: &mut CadSketch, x: Dynamic, y: Dynamic) -> RhaiResult<CadSketch> {
        let name = format!("e{}", sk.next_index);
        sketch_line_to_named(sk, x, y, &name)
    }

    /// Add a circular arc centered at `(cx, cy)` with `radius`, `start_deg`, and `sweep_deg` (degrees).
    #[rhai_fn(name = "arc", return_raw)]
    pub fn sketch_arc(
        sk: &mut CadSketch,
        cx: Dynamic,
        cy: Dynamic,
        radius: Dynamic,
        start_deg: Dynamic,
        sweep_deg: Dynamic,
        name: &str,
    ) -> RhaiResult<CadSketch> {
        let c = Vec2::new(to_f64(cx)?, to_f64(cy)?);
        let r = to_f64(radius)?;
        let start = to_f64(start_deg)?.to_radians();
        let sweep = to_f64(sweep_deg)?.to_radians();
        let seg = NamedSegment::arc(c, r, start, sweep, name);
        let end_pt = seg.segment.end();
        let start_pt = seg.segment.start();
        let mut next = sk.clone();
        if next.start.is_none() {
            next.start = Some(start_pt);
        }
        next.segments.push(seg);
        next.cursor = Some(end_pt);
        next.next_index += 1;
        Ok(next)
    }

    /// Add a rational conic arc from cursor through apex `(ax, ay)` to `(bx, by)` with weight `w`.
    #[rhai_fn(name = "conic_to", return_raw)]
    pub fn sketch_conic_to(
        sk: &mut CadSketch,
        ax: Dynamic,
        ay: Dynamic,
        bx: Dynamic,
        by: Dynamic,
        weight: Dynamic,
        name: &str,
    ) -> RhaiResult<CadSketch> {
        let from = sk
            .cursor
            .ok_or_else(|| cad_err("call move_to(x, y) before conic_to"))?;
        let apex = Vec2::new(to_f64(ax)?, to_f64(ay)?);
        let to = Vec2::new(to_f64(bx)?, to_f64(by)?);
        let w = to_f64(weight)?;
        let seg = Segment::conic(from, apex, to, w).map_err(cad_err)?;
        let mut next = sk.clone();
        next.segments.push(NamedSegment::new(seg, name));
        next.cursor = Some(to);
        next.next_index += 1;
        Ok(next)
    }

    /// Close the sketch (connecting back to the starting point if needed) and return a `Profile`.
    #[rhai_fn(name = "close", return_raw)]
    pub fn sketch_close(sk: &mut CadSketch) -> RhaiResult<CadProfile> {
        let start = sk.start.ok_or_else(|| cad_err("sketch is empty"))?;
        let cursor = sk.cursor.ok_or_else(|| cad_err("sketch is empty"))?;
        let mut segs = sk.segments.clone();
        if cursor.dist(start) > 1e-6 {
            let name = format!("e{}", sk.next_index);
            segs.push(NamedSegment::line(cursor, start, &name));
        }
        if segs.is_empty() {
            return Err(cad_err("sketch has no segments"));
        }
        Ok(CadProfile(Arc::new(Profile::outline(segs))))
    }
}

#[export_module]
mod primitive_mod {
    /// Axis-aligned box `(sx, sy, sz)` centered in XY, resting on Z=0..sz.
    #[rhai_fn(return_raw)]
    pub fn block(sx: Dynamic, sy: Dynamic, sz: Dynamic, tag: &str) -> RhaiResult<CadSolid> {
        let s = primitive::block(
            &Frame::WORLD,
            Vec3::new(to_f64(sx)?, to_f64(sy)?, to_f64(sz)?),
            tag,
        )
        .map_err(cad_err)?;
        Ok(CadSolid(Arc::new(s)))
    }

    /// Box `(sx, sy, sz)` placed on an explicit `Frame`.
    #[rhai_fn(name = "block", return_raw)]
    pub fn block_on(
        frame: CadFrame,
        sx: Dynamic,
        sy: Dynamic,
        sz: Dynamic,
        tag: &str,
    ) -> RhaiResult<CadSolid> {
        let s = primitive::block(
            &frame.0,
            Vec3::new(to_f64(sx)?, to_f64(sy)?, to_f64(sz)?),
            tag,
        )
        .map_err(cad_err)?;
        Ok(CadSolid(Arc::new(s)))
    }

    /// Cylinder of `radius` and `height` on the world XY plane (Z=0..height).
    #[rhai_fn(return_raw)]
    pub fn cylinder(radius: Dynamic, height: Dynamic, tag: &str) -> RhaiResult<CadSolid> {
        let s = primitive::cylinder(&Frame::WORLD, to_f64(radius)?, to_f64(height)?, tag)
            .map_err(cad_err)?;
        Ok(CadSolid(Arc::new(s)))
    }

    /// Cylinder of `radius` and `height` placed on an explicit `Frame`.
    #[rhai_fn(name = "cylinder", return_raw)]
    pub fn cylinder_on(
        frame: CadFrame,
        radius: Dynamic,
        height: Dynamic,
        tag: &str,
    ) -> RhaiResult<CadSolid> {
        let s = primitive::cylinder(&frame.0, to_f64(radius)?, to_f64(height)?, tag)
            .map_err(cad_err)?;
        Ok(CadSolid(Arc::new(s)))
    }

    /// Sphere of `radius` centered at the origin.
    #[rhai_fn(return_raw)]
    pub fn sphere(radius: Dynamic, tag: &str) -> RhaiResult<CadSolid> {
        let s = primitive::sphere(&Frame::WORLD, to_f64(radius)?, tag).map_err(cad_err)?;
        Ok(CadSolid(Arc::new(s)))
    }

    /// Sphere of `radius` centered at `frame`'s origin.
    #[rhai_fn(name = "sphere", return_raw)]
    pub fn sphere_on(frame: CadFrame, radius: Dynamic, tag: &str) -> RhaiResult<CadSolid> {
        let s = primitive::sphere(&frame.0, to_f64(radius)?, tag).map_err(cad_err)?;
        Ok(CadSolid(Arc::new(s)))
    }

    /// Ellipsoid with semi-axes `(rx, ry, rz)` centered at the origin.
    #[rhai_fn(return_raw)]
    pub fn ellipsoid(rx: Dynamic, ry: Dynamic, rz: Dynamic, tag: &str) -> RhaiResult<CadSolid> {
        let s = primitive::ellipsoid(
            &Frame::WORLD,
            Vec3::new(to_f64(rx)?, to_f64(ry)?, to_f64(rz)?),
            tag,
        )
        .map_err(cad_err)?;
        Ok(CadSolid(Arc::new(s)))
    }

    /// Torus in the XY plane with `major` radius and tube `minor` radius.
    #[rhai_fn(return_raw)]
    pub fn torus(major: Dynamic, minor: Dynamic, tag: &str) -> RhaiResult<CadSolid> {
        let s = primitive::torus(&Frame::WORLD, to_f64(major)?, to_f64(minor)?, tag)
            .map_err(cad_err)?;
        Ok(CadSolid(Arc::new(s)))
    }

    /// Torus placed on an explicit `Frame`.
    #[rhai_fn(name = "torus", return_raw)]
    pub fn torus_on(
        frame: CadFrame,
        major: Dynamic,
        minor: Dynamic,
        tag: &str,
    ) -> RhaiResult<CadSolid> {
        let s = primitive::torus(&frame.0, to_f64(major)?, to_f64(minor)?, tag).map_err(cad_err)?;
        Ok(CadSolid(Arc::new(s)))
    }

    /// Cone or frustum from `bottom_r` to `top_r` (set `top_r = 0` for a pointed cone) over `height`.
    #[rhai_fn(return_raw)]
    pub fn cone(
        bottom_r: Dynamic,
        top_r: Dynamic,
        height: Dynamic,
        tag: &str,
    ) -> RhaiResult<CadSolid> {
        let s = primitive::cone(
            &Frame::WORLD,
            to_f64(bottom_r)?,
            to_f64(top_r)?,
            to_f64(height)?,
            tag,
        )
        .map_err(cad_err)?;
        Ok(CadSolid(Arc::new(s)))
    }

    /// Cone or frustum placed on an explicit `Frame`.
    #[rhai_fn(name = "cone", return_raw)]
    pub fn cone_on(
        frame: CadFrame,
        bottom_r: Dynamic,
        top_r: Dynamic,
        height: Dynamic,
        tag: &str,
    ) -> RhaiResult<CadSolid> {
        let s = primitive::cone(
            &frame.0,
            to_f64(bottom_r)?,
            to_f64(top_r)?,
            to_f64(height)?,
            tag,
        )
        .map_err(cad_err)?;
        Ok(CadSolid(Arc::new(s)))
    }
}

#[export_module]
mod sweep_mod {
    /// Extrude a 2D `Profile` along +Z from the XY plane by `height`.
    #[rhai_fn(name = "extrude", return_raw)]
    pub fn extrude_xy(
        profile: &mut CadProfile,
        height: Dynamic,
        tag: &str,
    ) -> RhaiResult<CadSolid> {
        let s = sweep::extrude(&profile.0, &Frame::WORLD, to_f64(height)?, tag).map_err(cad_err)?;
        Ok(CadSolid(Arc::new(s)))
    }

    /// Extrude a 2D `Profile` along `frame`'s Z normal by `height`.
    #[rhai_fn(name = "extrude", return_raw)]
    pub fn extrude_on(
        profile: &mut CadProfile,
        frame: CadFrame,
        height: Dynamic,
        tag: &str,
    ) -> RhaiResult<CadSolid> {
        let s = sweep::extrude(&profile.0, &frame.0, to_f64(height)?, tag).map_err(cad_err)?;
        Ok(CadSolid(Arc::new(s)))
    }

    /// Revolve a 2D `Profile` on `frame` around axis `(origin, dir)` by `angle_deg` degrees.
    #[rhai_fn(name = "revolve", return_raw)]
    pub fn revolve_on(
        profile: &mut CadProfile,
        frame: CadFrame,
        origin: Dynamic,
        dir: Dynamic,
        angle_deg: Dynamic,
        tag: &str,
    ) -> RhaiResult<CadSolid> {
        let s = sweep::revolve(
            &profile.0,
            &frame.0,
            to_vec3(origin)?,
            to_vec3(dir)?,
            to_f64(angle_deg)?.to_radians(),
            tag,
        )
        .map_err(cad_err)?;
        Ok(CadSolid(Arc::new(s)))
    }

    /// Straight path leg of `length` for `profile.sweep_legs(...)`.
    #[rhai_fn(return_raw)]
    pub fn leg_line(length: Dynamic) -> RhaiResult<CadLeg> {
        Ok(CadLeg(Leg::Line {
            length: to_f64(length)?,
        }))
    }

    /// Smooth bend leg of `radius` through `angle_deg` degrees about `axis` (`[x,y,z]` or `vec3`).
    #[rhai_fn(return_raw)]
    pub fn leg_arc(radius: Dynamic, angle_deg: Dynamic, axis: Dynamic) -> RhaiResult<CadLeg> {
        Ok(CadLeg(Leg::Arc {
            radius: to_f64(radius)?,
            angle: to_f64(angle_deg)?.to_radians(),
            axis: to_vec3(axis)?,
        }))
    }

    /// Sharp mitered corner through `angle_deg` degrees about `axis` (`[x,y,z]` or `vec3`).
    #[rhai_fn(return_raw)]
    pub fn leg_miter(angle_deg: Dynamic, axis: Dynamic) -> RhaiResult<CadLeg> {
        Ok(CadLeg(Leg::Miter {
            angle: to_f64(angle_deg)?.to_radians(),
            axis: to_vec3(axis)?,
        }))
    }

    /// On-the-spot turn through `angle_deg` degrees about `axis`.
    #[rhai_fn(return_raw)]
    pub fn leg_turn(angle_deg: Dynamic, axis: Dynamic) -> RhaiResult<CadLeg> {
        Ok(CadLeg(Leg::Turn {
            angle: to_f64(angle_deg)?.to_radians(),
            axis: to_vec3(axis)?,
        }))
    }

    /// Sweep a 2D `Profile` placed on `frame` along an array of path `Leg`s (`leg_line`, `leg_arc`, `leg_miter`).
    #[rhai_fn(name = "sweep_legs", return_raw)]
    pub fn sweep_legs(
        profile: &mut CadProfile,
        frame: CadFrame,
        legs: Array,
        tag: &str,
    ) -> RhaiResult<CadSolid> {
        let mut parsed = Vec::with_capacity(legs.len());
        for item in legs {
            let l = item.try_cast::<CadLeg>().ok_or_else(|| {
                cad_err("sweep_legs expects an array of leg_line/leg_arc/leg_miter")
            })?;
            parsed.push(l.0);
        }
        let s = sweep::along(&profile.0, &frame.0, &parsed, tag).map_err(cad_err)?;
        Ok(CadSolid(Arc::new(s)))
    }

    /// Helical sweep of a 2D `Profile` on `frame` around `(origin, axis)` with `pitch` (mm/turn) and `turns`.
    #[rhai_fn(name = "helix", return_raw)]
    pub fn sweep_helix(
        profile: &mut CadProfile,
        frame: CadFrame,
        origin: Dynamic,
        axis: Dynamic,
        pitch: Dynamic,
        turns: Dynamic,
        tag: &str,
    ) -> RhaiResult<CadSolid> {
        let pitch_mm = to_f64(pitch)?;
        let n_turns = to_f64(turns)?;
        let screw = Helix {
            origin: to_vec3(origin)?,
            axis: to_vec3(axis)?,
            rise: pitch_mm / TAU,
            sign: 1.0,
        };
        let s = sweep::helix(&profile.0, &frame.0, &screw, n_turns * TAU, tag).map_err(cad_err)?;
        Ok(CadSolid(Arc::new(s)))
    }

    /// Create a loft `Section` combining a 2D `Profile` with a 3D `Frame`.
    pub fn section(profile: CadProfile, frame: CadFrame) -> CadSection {
        CadSection(Section::new((*profile.0).clone(), frame.0))
    }

    /// Smoothly loft a solid through an array of `section(profile, frame)` items.
    #[rhai_fn(return_raw)]
    pub fn loft(sections: Array, tag: &str) -> RhaiResult<CadSolid> {
        let parsed = parse_sections(sections)?;
        let s = loft::loft(&parsed, false, tag).map_err(cad_err)?;
        Ok(CadSolid(Arc::new(s)))
    }

    /// Ruled (straight-sided) loft through an array of `section(profile, frame)` items.
    #[rhai_fn(return_raw)]
    pub fn loft_ruled(sections: Array, tag: &str) -> RhaiResult<CadSolid> {
        let parsed = parse_sections(sections)?;
        let s = loft::loft(&parsed, true, tag).map_err(cad_err)?;
        Ok(CadSolid(Arc::new(s)))
    }

    /// Loft through `sections` and converge to a single 3D `apex` point (`[x,y,z]` or `vec3`).
    #[rhai_fn(return_raw)]
    pub fn loft_to_point(
        sections: Array,
        apex: Dynamic,
        ruled: bool,
        tag: &str,
    ) -> RhaiResult<CadSolid> {
        let parsed = parse_sections(sections)?;
        let s = loft::loft_to_point(&parsed, to_vec3(apex)?, ruled, tag).map_err(cad_err)?;
        Ok(CadSolid(Arc::new(s)))
    }
}

fn parse_sections(sections: Array) -> RhaiResult<Vec<Section>> {
    let mut out = Vec::with_capacity(sections.len());
    for item in sections {
        let sec = item
            .try_cast::<CadSection>()
            .ok_or_else(|| cad_err("loft expects an array of section(profile, frame)"))?;
        out.push(sec.0);
    }
    Ok(out)
}

#[export_module]
mod boolean_mod {
    /// Boolean union (`a + b`).
    #[rhai_fn(name = "+", return_raw)]
    pub fn op_union(a: CadSolid, b: CadSolid) -> RhaiResult<CadSolid> {
        Ok(CadSolid(Arc::new(
            boolean::union(&a.0, &b.0).map_err(cad_err)?,
        )))
    }

    /// Boolean union of two solids.
    #[rhai_fn(name = "union", return_raw)]
    pub fn m_union(a: &mut CadSolid, b: CadSolid) -> RhaiResult<CadSolid> {
        Ok(CadSolid(Arc::new(
            boolean::union(&a.0, &b.0).map_err(cad_err)?,
        )))
    }

    /// Boolean difference (`a - b`).
    #[rhai_fn(name = "-", return_raw)]
    pub fn op_diff(a: CadSolid, b: CadSolid) -> RhaiResult<CadSolid> {
        Ok(CadSolid(Arc::new(
            boolean::difference(&a.0, &b.0).map_err(cad_err)?,
        )))
    }

    /// Boolean difference: subtract `tool` from this solid.
    #[rhai_fn(name = "diff", return_raw)]
    pub fn m_diff(a: &mut CadSolid, tool: CadSolid) -> RhaiResult<CadSolid> {
        Ok(CadSolid(Arc::new(
            boolean::difference(&a.0, &tool.0).map_err(cad_err)?,
        )))
    }

    /// Boolean intersection (`a & b`).
    #[rhai_fn(name = "&", return_raw)]
    pub fn op_intersect(a: CadSolid, b: CadSolid) -> RhaiResult<CadSolid> {
        Ok(CadSolid(Arc::new(
            boolean::intersection(&a.0, &b.0).map_err(cad_err)?,
        )))
    }

    /// Boolean intersection of two solids.
    #[rhai_fn(name = "intersect", return_raw)]
    pub fn m_intersect(a: &mut CadSolid, b: CadSolid) -> RhaiResult<CadSolid> {
        Ok(CadSolid(Arc::new(
            boolean::intersection(&a.0, &b.0).map_err(cad_err)?,
        )))
    }

    /// Boolean union of an array of solids.
    #[rhai_fn(return_raw)]
    pub fn union_all(parts: Array) -> RhaiResult<CadSolid> {
        let solids: Vec<CadSolid> = parts
            .into_iter()
            .map(|x| {
                x.try_cast::<CadSolid>()
                    .ok_or_else(|| cad_err("union_all expects an array of Solids"))
            })
            .collect::<RhaiResult<_>>()?;
        let refs: Vec<&springrep::topo::Brep> = solids.iter().map(|s| s.0.as_ref()).collect();
        Ok(CadSolid(Arc::new(
            boolean::union_all(&refs).map_err(cad_err)?,
        )))
    }

    /// Subtract an array of tool solids from `target`.
    #[rhai_fn(return_raw)]
    pub fn diff_all(target: CadSolid, tools: Array) -> RhaiResult<CadSolid> {
        let solids: Vec<CadSolid> = tools
            .into_iter()
            .map(|x| {
                x.try_cast::<CadSolid>()
                    .ok_or_else(|| cad_err("diff_all expects an array of Solids"))
            })
            .collect::<RhaiResult<_>>()?;
        let refs: Vec<&springrep::topo::Brep> = solids.iter().map(|s| s.0.as_ref()).collect();
        Ok(CadSolid(Arc::new(
            boolean::difference_all(&target.0, &refs).map_err(cad_err)?,
        )))
    }

    /// Cut a solid by a plane `(origin, normal)` and keep the half on the normal's side.
    #[rhai_fn(name = "cut_plane", return_raw)]
    pub fn cut_plane(
        solid: &mut CadSolid,
        origin: Dynamic,
        normal: Dynamic,
    ) -> RhaiResult<CadSolid> {
        let (pos, _neg) =
            boolean::split(&solid.0, to_vec3(origin)?, to_vec3(normal)?).map_err(cad_err)?;
        Ok(CadSolid(Arc::new(pos)))
    }

    /// Split a solid by a plane `(origin, normal)`, returning `[positive_half, negative_half]`.
    #[rhai_fn(name = "split_plane", return_raw)]
    pub fn split_plane(
        solid: &mut CadSolid,
        origin: Dynamic,
        normal: Dynamic,
    ) -> RhaiResult<Array> {
        let (pos, neg) =
            boolean::split(&solid.0, to_vec3(origin)?, to_vec3(normal)?).map_err(cad_err)?;
        Ok(vec![
            Dynamic::from(CadSolid(Arc::new(pos))),
            Dynamic::from(CadSolid(Arc::new(neg))),
        ])
    }
}

#[export_module]
mod modify_mod {
    /// Translate a solid by `(dx, dy, dz)`.
    #[rhai_fn(name = "translate", return_raw)]
    pub fn solid_translate(
        solid: &mut CadSolid,
        dx: Dynamic,
        dy: Dynamic,
        dz: Dynamic,
    ) -> RhaiResult<CadSolid> {
        let mut copy = (*solid.0).clone();
        copy.transform(&Transform::translation(Vec3::new(
            to_f64(dx)?,
            to_f64(dy)?,
            to_f64(dz)?,
        )));
        Ok(CadSolid(Arc::new(copy)))
    }

    /// Rotate a solid around the X axis by `angle_deg` degrees.
    #[rhai_fn(name = "rotate_x", return_raw)]
    pub fn solid_rotate_x(solid: &mut CadSolid, angle_deg: Dynamic) -> RhaiResult<CadSolid> {
        let mut copy = (*solid.0).clone();
        copy.transform(&Transform::rotation(
            Vec3::ZERO,
            Vec3::X,
            to_f64(angle_deg)?.to_radians(),
        ));
        Ok(CadSolid(Arc::new(copy)))
    }

    /// Rotate a solid around the Y axis by `angle_deg` degrees.
    #[rhai_fn(name = "rotate_y", return_raw)]
    pub fn solid_rotate_y(solid: &mut CadSolid, angle_deg: Dynamic) -> RhaiResult<CadSolid> {
        let mut copy = (*solid.0).clone();
        copy.transform(&Transform::rotation(
            Vec3::ZERO,
            Vec3::Y,
            to_f64(angle_deg)?.to_radians(),
        ));
        Ok(CadSolid(Arc::new(copy)))
    }

    /// Rotate a solid around the Z axis by `angle_deg` degrees.
    #[rhai_fn(name = "rotate_z", return_raw)]
    pub fn solid_rotate_z(solid: &mut CadSolid, angle_deg: Dynamic) -> RhaiResult<CadSolid> {
        let mut copy = (*solid.0).clone();
        copy.transform(&Transform::rotation(
            Vec3::ZERO,
            Vec3::Z,
            to_f64(angle_deg)?.to_radians(),
        ));
        Ok(CadSolid(Arc::new(copy)))
    }

    /// Rotate a solid around an arbitrary axis `(origin, axis)` by `angle_deg` degrees.
    #[rhai_fn(name = "rotate", return_raw)]
    pub fn solid_rotate(
        solid: &mut CadSolid,
        origin: Dynamic,
        axis: Dynamic,
        angle_deg: Dynamic,
    ) -> RhaiResult<CadSolid> {
        let mut copy = (*solid.0).clone();
        copy.transform(&Transform::rotation(
            to_vec3(origin)?,
            to_vec3(axis)?,
            to_f64(angle_deg)?.to_radians(),
        ));
        Ok(CadSolid(Arc::new(copy)))
    }

    /// Uniformly scale a solid by factor `s`.
    #[rhai_fn(name = "scale", return_raw)]
    pub fn solid_scale(solid: &mut CadSolid, s: Dynamic) -> RhaiResult<CadSolid> {
        let k = to_f64(s)?;
        let a = Affine {
            m: [[k, 0.0, 0.0], [0.0, k, 0.0], [0.0, 0.0, k]],
            t: Vec3::ZERO,
        };
        let out = edit::affine(&solid.0, &a).map_err(cad_err)?;
        Ok(CadSolid(Arc::new(out)))
    }

    /// Non-uniformly scale a solid by `(sx, sy, sz)`.
    #[rhai_fn(name = "scale_xyz", return_raw)]
    pub fn solid_scale_xyz(
        solid: &mut CadSolid,
        sx: Dynamic,
        sy: Dynamic,
        sz: Dynamic,
    ) -> RhaiResult<CadSolid> {
        let a = Affine {
            m: [
                [to_f64(sx)?, 0.0, 0.0],
                [0.0, to_f64(sy)?, 0.0],
                [0.0, 0.0, to_f64(sz)?],
            ],
            t: Vec3::ZERO,
        };
        let out = edit::affine(&solid.0, &a).map_err(cad_err)?;
        Ok(CadSolid(Arc::new(out)))
    }

    /// Mirror a solid across the plane through `origin` with given `normal`.
    #[rhai_fn(name = "mirror", return_raw)]
    pub fn solid_mirror(
        solid: &mut CadSolid,
        origin: Dynamic,
        normal: Dynamic,
    ) -> RhaiResult<CadSolid> {
        let o = to_vec3(origin)?;
        let n = to_vec3(normal)?
            .unit()
            .ok_or_else(|| cad_err("mirror normal cannot be zero"))?;
        let m = [
            [1.0 - 2.0 * n.x * n.x, -2.0 * n.x * n.y, -2.0 * n.x * n.z],
            [-2.0 * n.y * n.x, 1.0 - 2.0 * n.y * n.y, -2.0 * n.y * n.z],
            [-2.0 * n.z * n.x, -2.0 * n.z * n.y, 1.0 - 2.0 * n.z * n.z],
        ];
        let t = n * (2.0 * n.dot(o));
        let out = edit::affine(&solid.0, &Affine { m, t }).map_err(cad_err)?;
        Ok(CadSolid(Arc::new(out)))
    }

    /// Fillet edges where named faces meet: `pairs` is `["a.end", "b.side"]` or `[["a.end", "b.side"], ...]`.
    #[rhai_fn(name = "fillet", return_raw)]
    pub fn solid_fillet(
        solid: &mut CadSolid,
        pairs: Dynamic,
        radius: Dynamic,
        tag: &str,
    ) -> RhaiResult<CadSolid> {
        let owned = to_face_pairs(pairs)?;
        let refs: Vec<(&str, &str)> = owned
            .iter()
            .map(|(a, b)| (a.as_str(), b.as_str()))
            .collect();
        let out = blend::fillet(&solid.0, &refs, to_f64(radius)?, tag).map_err(cad_err)?;
        Ok(CadSolid(Arc::new(out)))
    }

    /// Fillet every convex edge of the solid with `radius`.
    #[rhai_fn(name = "fillet_convex", return_raw)]
    pub fn solid_fillet_convex(
        solid: &mut CadSolid,
        radius: Dynamic,
        tag: &str,
    ) -> RhaiResult<CadSolid> {
        let edges = pick::convex_edges(&solid.0).map_err(cad_err)?;
        let out = blend::fillet_edges(&solid.0, &edges, to_f64(radius)?, tag).map_err(cad_err)?;
        Ok(CadSolid(Arc::new(out)))
    }

    /// Chamfer edges where named faces meet: `pairs` is `["a.end", "b.side"]` or `[["a.end", "b.side"], ...]`.
    #[rhai_fn(name = "chamfer", return_raw)]
    pub fn solid_chamfer(
        solid: &mut CadSolid,
        pairs: Dynamic,
        distance: Dynamic,
        tag: &str,
    ) -> RhaiResult<CadSolid> {
        let owned = to_face_pairs(pairs)?;
        let refs: Vec<(&str, &str)> = owned
            .iter()
            .map(|(a, b)| (a.as_str(), b.as_str()))
            .collect();
        let out = blend::chamfer(&solid.0, &refs, to_f64(distance)?, tag).map_err(cad_err)?;
        Ok(CadSolid(Arc::new(out)))
    }

    /// Chamfer every convex edge of the solid with `distance`.
    #[rhai_fn(name = "chamfer_convex", return_raw)]
    pub fn solid_chamfer_convex(
        solid: &mut CadSolid,
        distance: Dynamic,
        tag: &str,
    ) -> RhaiResult<CadSolid> {
        let edges = pick::convex_edges(&solid.0).map_err(cad_err)?;
        let out =
            blend::chamfer_edges(&solid.0, &edges, to_f64(distance)?, tag).map_err(cad_err)?;
        Ok(CadSolid(Arc::new(out)))
    }

    /// Hollow a solid inward to wall `thickness`, opening the named face(s) (`"box.end"` or `["f1", "f2"]`).
    #[rhai_fn(name = "shell", return_raw)]
    pub fn solid_shell(
        solid: &mut CadSolid,
        open_faces: Dynamic,
        thickness: Dynamic,
        tag: &str,
    ) -> RhaiResult<CadSolid> {
        let ids = resolve_faces(solid, open_faces)?;
        let out =
            edit::shell(&solid.0, &ids, to_f64(thickness)?, Wall::Inward, tag).map_err(cad_err)?;
        Ok(CadSolid(Arc::new(out)))
    }

    /// Hollow a solid outward to wall `thickness`, opening the named face(s).
    #[rhai_fn(name = "shell_outward", return_raw)]
    pub fn solid_shell_outward(
        solid: &mut CadSolid,
        open_faces: Dynamic,
        thickness: Dynamic,
        tag: &str,
    ) -> RhaiResult<CadSolid> {
        let ids = resolve_faces(solid, open_faces)?;
        let out =
            edit::shell(&solid.0, &ids, to_f64(thickness)?, Wall::Outward, tag).map_err(cad_err)?;
        Ok(CadSolid(Arc::new(out)))
    }

    /// Offset every face of the solid outward (positive) or inward (negative) by `distance`.
    #[rhai_fn(name = "offset", return_raw)]
    pub fn solid_offset(
        solid: &mut CadSolid,
        distance: Dynamic,
        tag: &str,
    ) -> RhaiResult<CadSolid> {
        let out = edit::offset(&solid.0, to_f64(distance)?, tag).map_err(cad_err)?;
        Ok(CadSolid(Arc::new(out)))
    }

    /// Taper (draft) the named face(s) by `angle_deg` degrees relative to `neutral_frame`.
    #[rhai_fn(name = "draft", return_raw)]
    pub fn solid_draft(
        solid: &mut CadSolid,
        faces: Dynamic,
        neutral: CadFrame,
        angle_deg: Dynamic,
    ) -> RhaiResult<CadSolid> {
        let ids = resolve_faces(solid, faces)?;
        let out = edit::draft(&solid.0, &ids, &neutral.0, to_f64(angle_deg)?.to_radians())
            .map_err(cad_err)?;
        Ok(CadSolid(Arc::new(out)))
    }

    /// Offset specific named face(s) along their outward normals by `distance`.
    #[rhai_fn(name = "offset_faces", return_raw)]
    pub fn solid_offset_faces(
        solid: &mut CadSolid,
        faces: Dynamic,
        distance: Dynamic,
    ) -> RhaiResult<CadSolid> {
        let ids = resolve_faces(solid, faces)?;
        let d = to_f64(distance)?;
        let map: HashMap<FaceId, f64> = ids.into_iter().map(|id| (id, d)).collect();
        let out = edit::offset_faces(&solid.0, &map).map_err(cad_err)?;
        Ok(CadSolid(Arc::new(out)))
    }
}

#[export_module]
mod query_mod {
    /// Exact volume of the solid in mm³.
    #[rhai_fn(name = "volume")]
    pub fn solid_volume(solid: &mut CadSolid) -> f64 {
        measure::volume(&solid.0)
    }

    /// Exact surface area of the solid in mm².
    #[rhai_fn(name = "area")]
    pub fn solid_area(solid: &mut CadSolid) -> f64 {
        measure::area(&solid.0)
    }

    /// Number of B-rep faces on the solid.
    #[rhai_fn(name = "face_count")]
    pub fn solid_face_count(solid: &mut CadSolid) -> i64 {
        solid.0.face_count() as i64
    }

    /// Sorted list of all face history names (e.g. `"plate.end"`, `"bore.side"`) on this solid.
    #[rhai_fn(name = "face_names")]
    pub fn solid_face_names(solid: &mut CadSolid) -> Array {
        solid
            .0
            .name_counts()
            .into_keys()
            .map(Dynamic::from)
            .collect()
    }

    /// Exact axis-aligned bounding box as a map `#{ min, max, size, center }`.
    #[rhai_fn(name = "bbox")]
    pub fn solid_bbox(solid: &mut CadSolid) -> Map {
        let bb = measure::bbox(&solid.0);
        let mut m = Map::new();
        m.insert("min".into(), Dynamic::from(CadVec3(bb.min)));
        m.insert("max".into(), Dynamic::from(CadVec3(bb.max)));
        m.insert("size".into(), Dynamic::from(CadVec3(bb.max - bb.min)));
        m.insert("center".into(), Dynamic::from(CadVec3(bb.center())));
        m
    }

    /// Closest exact distance in mm between two solids.
    #[rhai_fn(name = "distance_to", return_raw)]
    pub fn solid_distance_to(a: &mut CadSolid, b: CadSolid) -> RhaiResult<f64> {
        let res = distance::closest(
            &a.0,
            &distance::Selection::body(&a.0),
            &b.0,
            &distance::Selection::body(&b.0),
        )
        .map_err(cad_err)?;
        Ok(res.distance)
    }

    /// Returns `true` if the solid passes `springrep`'s full B-rep validity checker.
    #[rhai_fn(name = "is_valid")]
    pub fn solid_is_valid(solid: &mut CadSolid) -> bool {
        check::check(&solid.0).is_empty()
    }
}

#[export_module]
mod cam_mod {
    use cam_model::ToolKind;

    // ---------------------------------------------------------------------
    // Tool constructors
    // ---------------------------------------------------------------------

    /// Create a flat square end mill with diameter `d` (mm).
    #[rhai_fn(name = "end_mill", return_raw)]
    pub fn end_mill_1(d: Dynamic) -> RhaiResult<CadCamTool> {
        CadCamTool::new(to_f64(d)?, ToolKind::EndMill, None)
    }

    /// Create a flat square end mill with diameter `d` (mm) and options map (`rpm`, `feed`, `plunge`, `flute_len`, `flutes`, `number`).
    #[rhai_fn(name = "end_mill", return_raw)]
    pub fn end_mill_2(d: Dynamic, opts: Map) -> RhaiResult<CadCamTool> {
        CadCamTool::new(to_f64(d)?, ToolKind::EndMill, Some(&opts))
    }

    /// Create a ball-nose end mill with diameter `d` (mm).
    #[rhai_fn(name = "ball_mill", return_raw)]
    pub fn ball_mill_1(d: Dynamic) -> RhaiResult<CadCamTool> {
        CadCamTool::new(to_f64(d)?, ToolKind::BallMill, None)
    }

    /// Create a ball-nose end mill with diameter `d` (mm) and options map.
    #[rhai_fn(name = "ball_mill", return_raw)]
    pub fn ball_mill_2(d: Dynamic, opts: Map) -> RhaiResult<CadCamTool> {
        CadCamTool::new(to_f64(d)?, ToolKind::BallMill, Some(&opts))
    }

    /// Create a bull-nose (corner-radius) end mill with diameter `d` and `corner_r` (mm).
    #[rhai_fn(name = "bull_mill", return_raw)]
    pub fn bull_mill_2(d: Dynamic, corner_r: Dynamic) -> RhaiResult<CadCamTool> {
        let dia = to_f64(d)?;
        let r = to_f64(corner_r)?;
        CadCamTool::new(dia, ToolKind::BullNose { corner_radius: r }, None)
    }

    /// Create a bull-nose end mill with diameter `d`, `corner_r` (mm), and options map.
    #[rhai_fn(name = "bull_mill", return_raw)]
    pub fn bull_mill_3(d: Dynamic, corner_r: Dynamic, opts: Map) -> RhaiResult<CadCamTool> {
        let dia = to_f64(d)?;
        let r = to_f64(corner_r)?;
        CadCamTool::new(dia, ToolKind::BullNose { corner_radius: r }, Some(&opts))
    }

    /// Create a twist drill bit with diameter `d` (mm, 118° point angle).
    #[rhai_fn(name = "drill_bit", return_raw)]
    pub fn drill_bit_1(d: Dynamic) -> RhaiResult<CadCamTool> {
        CadCamTool::new(
            to_f64(d)?,
            ToolKind::Drill {
                point_angle_deg: 118.0,
            },
            None,
        )
    }

    /// Create a twist drill bit with diameter `d` (mm) and options map (`rpm`, `feed`, `flute_len`, `number`).
    #[rhai_fn(name = "drill_bit", return_raw)]
    pub fn drill_bit_2(d: Dynamic, opts: Map) -> RhaiResult<CadCamTool> {
        let angle = opts
            .get("angle")
            .and_then(|v| to_f64(v.clone()).ok())
            .unwrap_or(118.0);
        CadCamTool::new(
            to_f64(d)?,
            ToolKind::Drill {
                point_angle_deg: angle,
            },
            Some(&opts),
        )
    }

    /// Create a chamfer mill with cutting diameter `d` (mm) and full included angle `angle_deg` (e.g. 90).
    #[rhai_fn(name = "chamfer_mill", return_raw)]
    pub fn chamfer_mill_2(d: Dynamic, angle_deg: Dynamic) -> RhaiResult<CadCamTool> {
        CadCamTool::new(
            to_f64(d)?,
            ToolKind::ChamferMill {
                included_angle_deg: to_f64(angle_deg)?,
                tip_diameter: 0.0,
            },
            None,
        )
    }

    /// Create a chamfer mill with diameter `d`, included angle `angle_deg`, and options map (`tip_diameter`, `rpm`, `feed`, `number`).
    #[rhai_fn(name = "chamfer_mill", return_raw)]
    pub fn chamfer_mill_3(d: Dynamic, angle_deg: Dynamic, opts: Map) -> RhaiResult<CadCamTool> {
        CadCamTool::new(
            to_f64(d)?,
            ToolKind::ChamferMill {
                included_angle_deg: to_f64(angle_deg)?,
                tip_diameter: 0.0,
            },
            Some(&opts),
        )
    }

    /// Create a face/shell mill with diameter `d` (mm).
    #[rhai_fn(name = "face_mill", return_raw)]
    pub fn face_mill_1(d: Dynamic) -> RhaiResult<CadCamTool> {
        CadCamTool::new(to_f64(d)?, ToolKind::FaceMill, None)
    }

    /// Create a face/shell mill with diameter `d` (mm) and options map.
    #[rhai_fn(name = "face_mill", return_raw)]
    pub fn face_mill_2(d: Dynamic, opts: Map) -> RhaiResult<CadCamTool> {
        CadCamTool::new(to_f64(d)?, ToolKind::FaceMill, Some(&opts))
    }

    /// Create a carving V-bit with diameter `d` (mm) and full included V angle `angle_deg` (e.g. 60 or 90).
    #[rhai_fn(name = "v_bit", return_raw)]
    pub fn v_bit_2(d: Dynamic, angle_deg: Dynamic) -> RhaiResult<CadCamTool> {
        CadCamTool::new(
            to_f64(d)?,
            ToolKind::VBit {
                included_angle_deg: to_f64(angle_deg)?,
                tip_radius: 0.0,
            },
            None,
        )
    }

    /// Create a carving V-bit with diameter `d`, V angle `angle_deg`, and options map (`tip_radius`, `rpm`, `feed`, `number`).
    #[rhai_fn(name = "v_bit", return_raw)]
    pub fn v_bit_3(d: Dynamic, angle_deg: Dynamic, opts: Map) -> RhaiResult<CadCamTool> {
        CadCamTool::new(
            to_f64(d)?,
            ToolKind::VBit {
                included_angle_deg: to_f64(angle_deg)?,
                tip_radius: 0.0,
            },
            Some(&opts),
        )
    }

    // ---------------------------------------------------------------------
    // CAM Job setup & operations
    // ---------------------------------------------------------------------

    /// Create a 2.5D CAM manufacturing job targeting `part` with default stock bounds.
    #[rhai_fn(name = "cam_job", return_raw)]
    pub fn cam_job_1(part: CadSolid) -> RhaiResult<CadCamJob> {
        CadCamJob::new(part, None)
    }

    /// Create a 2.5D CAM job targeting `part` with setup options (`stock_margin`, `stock_top`, `stock_bottom`, `clearance`, `retract`, `origin`, `post`, `rpm`, `sim_resolution`).
    #[rhai_fn(name = "cam_job", return_raw)]
    pub fn cam_job_2(part: CadSolid, opts: Map) -> RhaiResult<CadCamJob> {
        CadCamJob::new(part, Some(&opts))
    }

    /// Add a facing operation across the top of the raw stock down to the part top.
    #[rhai_fn(name = "face", return_raw)]
    pub fn job_face_1(job: &mut CadCamJob, tool: CadCamTool) -> RhaiResult<CadCamJob> {
        job.add_face(&tool, None)?;
        Ok(job.clone())
    }

    /// Add a facing operation with options (`depth`, `face`, `stepdown`, `overlap`, `overshoot`, `direction`, `feed`, `rpm`, `name`).
    #[rhai_fn(name = "face", return_raw)]
    pub fn job_face_2(job: &mut CadCamJob, tool: CadCamTool, opts: Map) -> RhaiResult<CadCamJob> {
        job.add_face(&tool, Some(&opts))?;
        Ok(job.clone())
    }

    /// Clear a pocket by planar face name (e.g. `"pocket.floor"`) or `Profile` using default stepdown/plunge.
    #[rhai_fn(name = "pocket", return_raw)]
    pub fn job_pocket_2(
        job: &mut CadCamJob,
        tool: CadCamTool,
        target: Dynamic,
    ) -> RhaiResult<CadCamJob> {
        job.add_pocket(&tool, target, None)?;
        Ok(job.clone())
    }

    /// Clear a pocket by face name(s) or `Profile` with options (`stepdown`, `engagement` / `adaptive: true`, `overlap`, `finish`, `plunge`, `lead_in`, `lead_out`, `depth`, `feed`, `climb`, `name`).
    #[rhai_fn(name = "pocket", return_raw)]
    pub fn job_pocket_3(
        job: &mut CadCamJob,
        tool: CadCamTool,
        target: Dynamic,
        opts: Map,
    ) -> RhaiResult<CadCamJob> {
        job.add_pocket(&tool, target, Some(&opts))?;
        Ok(job.clone())
    }

    /// Profile (contour) the outer silhouette of the part with default cutting parameters.
    #[rhai_fn(name = "profile", return_raw)]
    pub fn job_profile_1(job: &mut CadCamJob, tool: CadCamTool) -> RhaiResult<CadCamJob> {
        job.add_profile(&tool, None, None)?;
        Ok(job.clone())
    }

    /// Profile (contour) a named face boundary, `"silhouette"`, or `Profile` (or pass an options map to profile the silhouette).
    #[rhai_fn(name = "profile", return_raw)]
    pub fn job_profile_2(
        job: &mut CadCamJob,
        tool: CadCamTool,
        target_or_opts: Dynamic,
    ) -> RhaiResult<CadCamJob> {
        if let Some(opts) = target_or_opts.clone().try_cast::<Map>() {
            job.add_profile(&tool, None, Some(&opts))?;
        } else {
            job.add_profile(&tool, Some(target_or_opts), None)?;
        }
        Ok(job.clone())
    }

    /// Profile (contour) a named face, `"silhouette"`, or `Profile` with options (`side`: `"outside"|"inside"|"on"`, `stepdown`, `stepover`, `engagement`/`adaptive`, `finish`, `depth`, `plunge`, `lead_in`, `lead_out`, `feed`, `name`).
    #[rhai_fn(name = "profile", return_raw)]
    pub fn job_profile_3(
        job: &mut CadCamJob,
        tool: CadCamTool,
        target: Dynamic,
        opts: Map,
    ) -> RhaiResult<CadCamJob> {
        job.add_profile(&tool, Some(target), Some(&opts))?;
        Ok(job.clone())
    }

    /// Drill cylindrical holes matched by face name(s) (e.g. `"bolt.side"`) or `[[x, y], ...]` points.
    #[rhai_fn(name = "drill", return_raw)]
    pub fn job_drill_2(
        job: &mut CadCamJob,
        tool: CadCamTool,
        target: Dynamic,
    ) -> RhaiResult<CadCamJob> {
        job.add_drill(&tool, target, None)?;
        Ok(job.clone())
    }

    /// Drill cylindrical holes with options (`peck`, `dwell`, `depth`, `start_offset`, `feed`, `rpm`, `name`).
    #[rhai_fn(name = "drill", return_raw)]
    pub fn job_drill_3(
        job: &mut CadCamJob,
        tool: CadCamTool,
        target: Dynamic,
        opts: Map,
    ) -> RhaiResult<CadCamJob> {
        job.add_drill(&tool, target, Some(&opts))?;
        Ok(job.clone())
    }

    /// Chamfer (bevel) the closed edge of a named planar face or `Profile` with a chamfer mill or V-bit.
    #[rhai_fn(name = "chamfer", return_raw)]
    pub fn job_chamfer_2(
        job: &mut CadCamJob,
        tool: CadCamTool,
        target: Dynamic,
    ) -> RhaiResult<CadCamJob> {
        job.add_chamfer(&tool, target, None)?;
        Ok(job.clone())
    }

    /// Chamfer a face boundary or `Profile` with options (`width`, `side`, `depth`, `top_z`, `feed`, `rpm`, `name`).
    #[rhai_fn(name = "chamfer", return_raw)]
    pub fn job_chamfer_3(
        job: &mut CadCamJob,
        tool: CadCamTool,
        target: Dynamic,
        opts: Map,
    ) -> RhaiResult<CadCamJob> {
        job.add_chamfer(&tool, target, Some(&opts))?;
        Ok(job.clone())
    }

    /// Engrave along a `Profile` or planar face boundary using a V-bit.
    #[rhai_fn(name = "engrave", return_raw)]
    pub fn job_engrave_2(
        job: &mut CadCamJob,
        tool: CadCamTool,
        target: Dynamic,
    ) -> RhaiResult<CadCamJob> {
        job.add_engrave(&tool, target, None)?;
        Ok(job.clone())
    }

    /// Engrave along a `Profile` or face boundary with options (`depth`, `stepdown`, `closed`, `top_z`, `feed`, `rpm`, `name`).
    #[rhai_fn(name = "engrave", return_raw)]
    pub fn job_engrave_3(
        job: &mut CadCamJob,
        tool: CadCamTool,
        target: Dynamic,
        opts: Map,
    ) -> RhaiResult<CadCamJob> {
        job.add_engrave(&tool, target, Some(&opts))?;
        Ok(job.clone())
    }
}

pub const DEFAULT_PALETTE: &[&str] = &[
    "#5b9bd5", // CAD steel blue
    "#e08b49", // anodized copper
    "#58b38a", // sage teal
    "#c96b8c", // rose alloy
    "#9b7ed9", // violet anodized
    "#d4b44a", // brass
];

pub fn build_engine(
    scene: Option<Rc<RefCell<Vec<SceneItem>>>>,
    logs: Option<Rc<RefCell<Vec<String>>>>,
    cam_out: Option<Rc<RefCell<Vec<CadCamJob>>>>,
    tool_library: Option<Rc<Vec<ToolLibraryEntry>>>,
) -> Engine {
    let mut engine = Engine::new();
    engine.set_max_operations(500_000);
    engine.set_max_call_levels(64);
    engine.set_max_expr_depths(64, 64);

    engine.register_type_with_name::<CadVec2>("Vec2");
    engine.register_type_with_name::<CadVec3>("Vec3");
    engine.register_type_with_name::<CadFrame>("Frame");
    engine.register_type_with_name::<CadProfile>("Profile");
    engine.register_type_with_name::<CadSketch>("Sketch");
    engine.register_type_with_name::<CadLeg>("Leg");
    engine.register_type_with_name::<CadSection>("Section");
    engine.register_type_with_name::<CadSolid>("Solid");
    engine.register_type_with_name::<CadCamTool>("CamTool");
    engine.register_type_with_name::<CadCamJob>("CamJob");

    engine.register_global_module(exported_module!(math_mod).into());
    engine.register_global_module(exported_module!(profile_mod).into());
    engine.register_global_module(exported_module!(primitive_mod).into());
    engine.register_global_module(exported_module!(sweep_mod).into());
    engine.register_global_module(exported_module!(boolean_mod).into());
    engine.register_global_module(exported_module!(modify_mod).into());
    engine.register_global_module(exported_module!(query_mod).into());
    engine.register_global_module(exported_module!(cam_mod).into());

    let lib = tool_library.unwrap_or_else(|| Rc::new(default_tool_library()));
    let lib_1 = lib.clone();
    let lib_2 = lib;

    // Register scene-collection helpers `show(...)`, `show_cam(...)`, and Tool Library lookup `tool(...)`
    let scene_for_1 = scene.clone();
    engine
        .register_fn("show", move |solid: CadSolid| {
            if let Some(ref s) = scene_for_1 {
                let mut list = s.borrow_mut();
                let idx = list.len();
                let color = DEFAULT_PALETTE[idx % DEFAULT_PALETTE.len()].to_string();
                list.push(SceneItem {
                    name: format!("part_{}", idx + 1),
                    color,
                    solid,
                });
            }
        })
        .register_fn("show", {
            let scene_for_2 = scene.clone();
            move |solid: CadSolid, color: &str| {
                if let Some(ref s) = scene_for_2 {
                    let mut list = s.borrow_mut();
                    let idx = list.len();
                    list.push(SceneItem {
                        name: format!("part_{}", idx + 1),
                        color: color.to_string(),
                        solid,
                    });
                }
            }
        })
        .register_fn("show_named", {
            let scene_for_3 = scene;
            move |solid: CadSolid, name: &str, color: &str| {
                if let Some(ref s) = scene_for_3 {
                    s.borrow_mut().push(SceneItem {
                        name: name.to_string(),
                        color: color.to_string(),
                        solid,
                    });
                }
            }
        })
        .register_fn("show_cam", move |job: CadCamJob| {
            if let Some(ref list) = cam_out {
                list.borrow_mut().push(job);
            }
        })
        .register_fn("tool", move |key: Dynamic| -> RhaiResult<CadCamTool> {
            let entry = lookup_tool(&lib_1, &key)?;
            entry.to_cam_tool(None)
        })
        .register_fn(
            "tool",
            move |key: Dynamic, opts: Map| -> RhaiResult<CadCamTool> {
                let entry = lookup_tool(&lib_2, &key)?;
                entry.to_cam_tool(Some(&opts))
            },
        );

    if let Some(log_sink) = logs {
        engine.on_print(move |text| {
            let mut l = log_sink.borrow_mut();
            if l.len() < 200 {
                l.push(text.to_string());
            }
        });
    }

    engine
}

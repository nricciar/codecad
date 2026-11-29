use std::collections::HashSet;

use cam_geo::{Contour, Point, Polygon, union};
use cam_sim::Heightfield;
use springrep::{
    geom::Surface,
    math::{Aabb, Frame},
    measure,
    mesh::{self, MeshOptions},
    pick,
    profile::Profile,
    topo::{Brep, FaceId, LoopId},
};

/// Chord/angle options used when sampling exact B-rep curves into 2D CAM contours.
fn cam_curve_opts() -> MeshOptions {
    MeshOptions::new(0.02, 0.08)
}

/// Extracted planar region(s) at a single Z elevation in CAD coordinates.
#[derive(Clone, Debug)]
pub struct ExtractedPlanarRegion {
    /// Plane elevation in CAD coordinates (mm).
    pub z_cad: f64,
    /// One or more normalized 2D polygons (outer CCW, holes/islands CW).
    pub polygons: Vec<Polygon>,
}

/// Extracted vertical cylindrical hole feature in CAD coordinates.
#[derive(Clone, Debug)]
pub struct ExtractedHole {
    pub center: [f64; 2],
    pub diameter: f64,
    pub z_top: f64,
    pub z_bottom: f64,
}

fn push_dedup(pts: &mut Vec<Point>, p: Point) {
    const EPS2: f64 = 1e-10;
    if let Some(last) = pts.last()
        && last.distance_sq(p) <= EPS2
    {
        return;
    }
    pts.push(p);
}

fn finish_contour(mut pts: Vec<Point>) -> Result<Contour, String> {
    const EPS2: f64 = 1e-10;
    while pts.len() >= 2 && pts.first().unwrap().distance_sq(*pts.last().unwrap()) <= EPS2 {
        pts.pop();
    }
    let c = Contour::new(pts);
    if !c.is_valid() {
        return Err("extracted contour is degenerate (fewer than 3 non-collinear points)".into());
    }
    Ok(c)
}

/// Convert a 2D `springrep::Profile` (in XY sketch coordinates) into a `cam_geo::Polygon`.
pub fn profile_to_polygon(profile: &Profile) -> Result<Polygon, String> {
    if profile.loops.is_empty() {
        return Err("profile has no loops".into());
    }
    let opt = cam_curve_opts();
    let frame = Frame::WORLD;

    let mut contours = Vec::with_capacity(profile.loops.len());
    for ploop in &profile.loops {
        let mut pts = Vec::new();
        for ns in &ploop.segments {
            let placed = ns.segment.place(&frame);
            let params = mesh::edge_params(&placed.curve, placed.range.0, placed.range.1, &opt);
            if params.len() < 2 {
                continue;
            }
            if placed.forward {
                for &t in &params {
                    let p = placed.curve.eval(t);
                    push_dedup(&mut pts, Point::new(p.x, p.y));
                }
            } else {
                for &t in params.iter().rev() {
                    let p = placed.curve.eval(t);
                    push_dedup(&mut pts, Point::new(p.x, p.y));
                }
            }
        }
        contours.push(finish_contour(pts)?);
    }

    let outer = contours.remove(0);
    Polygon::with_holes(outer, contours).map_err(|e| format!("invalid profile polygon: {e}"))
}

/// Sample a B-rep loop projected onto the XY plane as a `cam_geo::Contour`.
pub fn loop_to_contour(brep: &Brep, lp_id: LoopId) -> Result<Contour, String> {
    let opt = cam_curve_opts();
    let lp = brep.lp(lp_id);
    let mut pts = Vec::new();

    for &coedge_id in &lp.coedges {
        let coedge = brep.coedge(coedge_id);
        let edge = brep.edge(coedge.edge);
        let Some(curve) = &edge.curve else {
            continue;
        };
        let params = mesh::edge_params(curve, edge.range.0, edge.range.1, &opt);
        if params.len() < 2 {
            continue;
        }
        if coedge.reversed {
            for &t in params.iter().rev() {
                let p = curve.eval(t);
                push_dedup(&mut pts, Point::new(p.x, p.y));
            }
        } else {
            for &t in &params {
                let p = curve.eval(t);
                push_dedup(&mut pts, Point::new(p.x, p.y));
            }
        }
    }

    finish_contour(pts)
}

/// Compute the Z range `[min_z, max_z]` covered by all edges of a face.
fn face_z_range(brep: &Brep, face_id: FaceId) -> (f64, f64) {
    let face = brep.face(face_id);
    let opt = MeshOptions::new(0.25, 0.4);
    let mut z_min = f64::INFINITY;
    let mut z_max = f64::NEG_INFINITY;

    for &lp_id in &face.loops {
        for &cid in &brep.lp(lp_id).coedges {
            let coedge = brep.coedge(cid);
            let edge = brep.edge(coedge.edge);
            let sv = brep.vertex(edge.start).point.z;
            let ev = brep.vertex(edge.end).point.z;
            z_min = z_min.min(sv).min(ev);
            z_max = z_max.max(sv).max(ev);
            if let Some(curve) = &edge.curve {
                let params = mesh::edge_params(curve, edge.range.0, edge.range.1, &opt);
                for t in params {
                    let z = curve.eval(t).z;
                    z_min = z_min.min(z);
                    z_max = z_max.max(z);
                }
            }
        }
    }

    (z_min, z_max)
}

/// Determine whether an inner loop on a horizontal face at `face_z` bounds a raised island
/// (material extending above `face_z`) versus a recessed hole/sub-pocket going downward.
fn is_raised_island_loop(brep: &Brep, lp_id: LoopId, face_z: f64) -> bool {
    let lp = brep.lp(lp_id);
    let mut saw_partner = false;
    for &cid in &lp.coedges {
        if let Some(partner) = brep.partner(cid) {
            saw_partner = true;
            let adj_face = brep.coedge_face(partner);
            let (_, adj_max_z) = face_z_range(brep, adj_face);
            if adj_max_z > face_z + 1e-3 {
                return true;
            }
        }
    }
    // If topology had no partner, be conservative and treat as an island so we don't gouge.
    !saw_partner
}

/// Resolve face names on a B-rep and extract horizontal planar region(s) + their CAD Z elevation.
///
/// When `islands_only` is true (e.g. for pockets), inner loops that lead downward into
/// through-holes or deeper sub-pockets are omitted so the cutter clears cleanly across them,
/// while raised islands (bosses sticking up above the floor) are preserved as islands.
pub fn extract_planar_region(
    brep: &Brep,
    face_names: &[String],
    islands_only: bool,
) -> Result<ExtractedPlanarRegion, String> {
    let mut face_ids: Vec<FaceId> = Vec::new();
    for name in face_names {
        let matched = pick::faces_named(brep, name);
        if matched.is_empty() {
            return Err(format!("no face named '{name}'"));
        }
        for id in matched {
            if !face_ids.contains(&id) {
                face_ids.push(id);
            }
        }
    }

    let mut target_z: Option<f64> = None;
    let mut raw_polys: Vec<Polygon> = Vec::new();

    for fid in face_ids {
        let face = brep.face(fid);
        let Surface::Plane(plane) = &face.surface else {
            return Err(format!(
                "face '{}' is a {}, expected a horizontal planar face",
                face_names.join(", "),
                face.surface.kind()
            ));
        };
        if plane.frame.z.z.abs() < 0.999 {
            return Err(format!(
                "face '{}' is not horizontal (normal Z = {:.3})",
                face_names.join(", "),
                plane.frame.z.z
            ));
        }

        let z = plane.frame.origin.z;
        match target_z {
            None => target_z = Some(z),
            Some(prev) if (prev - z).abs() > 1e-2 => {
                return Err(format!(
                    "selected faces '{}' are at different Z heights ({prev:.3} mm vs {z:.3} mm)",
                    face_names.join(", ")
                ));
            }
            _ => {}
        }

        if face.loops.is_empty() {
            continue;
        }
        let outer = loop_to_contour(brep, face.loops[0])?;
        let mut holes = Vec::new();
        for &inner_lp in &face.loops[1..] {
            if !islands_only || is_raised_island_loop(brep, inner_lp, z) {
                if let Ok(h) = loop_to_contour(brep, inner_lp) {
                    holes.push(h);
                }
            }
        }
        let poly =
            Polygon::with_holes(outer, holes).map_err(|e| format!("invalid face polygon: {e}"))?;
        raw_polys.push(poly);
    }

    let Some(z_cad) = target_z else {
        return Err("no horizontal planar faces matched".into());
    };
    if raw_polys.is_empty() {
        return Err("matched planar faces had no boundary loops".into());
    }

    let polygons = if raw_polys.len() == 1 {
        raw_polys
    } else {
        union(&raw_polys, &[]).unwrap_or(raw_polys)
    };

    Ok(ExtractedPlanarRegion { z_cad, polygons })
}

/// Resolve vertical cylindrical faces by name and group split seam faces into unique holes.
pub fn extract_cylindrical_holes(
    brep: &Brep,
    face_names: &[String],
) -> Result<Vec<ExtractedHole>, String> {
    let mut face_ids: Vec<FaceId> = Vec::new();
    for name in face_names {
        let matched = pick::faces_named(brep, name);
        if matched.is_empty() {
            return Err(format!("no face named '{name}'"));
        }
        for id in matched {
            if !face_ids.contains(&id) {
                face_ids.push(id);
            }
        }
    }

    let mut holes: Vec<ExtractedHole> = Vec::new();
    for fid in face_ids {
        let face = brep.face(fid);
        let Surface::Cylinder(cyl) = &face.surface else {
            continue;
        };
        if cyl.frame.z.z.abs() < 0.999 {
            continue;
        }
        let cx = cyl.frame.origin.x;
        let cy = cyl.frame.origin.y;
        let dia = 2.0 * cyl.radius;
        let (z_min, z_max) = face_z_range(brep, fid);
        if !z_min.is_finite() || !z_max.is_finite() {
            continue;
        }

        if let Some(existing) = holes.iter_mut().find(|h| {
            (h.center[0] - cx).hypot(h.center[1] - cy) < 1e-2 && (h.diameter - dia).abs() < 1e-2
        }) {
            existing.z_bottom = existing.z_bottom.min(z_min);
            existing.z_top = existing.z_top.max(z_max);
        } else {
            holes.push(ExtractedHole {
                center: [cx, cy],
                diameter: dia,
                z_top: z_max,
                z_bottom: z_min,
            });
        }
    }

    if holes.is_empty() {
        return Err(format!(
            "no vertical cylindrical holes found for '{}'",
            face_names.join(", ")
        ));
    }

    // Sort deterministically (row-major by Y then X) for clean drill ordering.
    holes.sort_by(|a, b| {
        a.center[1]
            .total_cmp(&b.center[1])
            .then_with(|| a.center[0].total_cmp(&b.center[0]))
    });

    Ok(holes)
}

/// Extract the outer 2D XY silhouette contour of a `springrep::Brep`.
pub fn extract_silhouette(brep: &Brep) -> Result<Polygon, String> {
    let mut polys: Vec<Polygon> = Vec::new();

    // Fast exact pass: collect every horizontal planar face outer loop.
    let mut non_horiz_faces = HashSet::new();
    for fid in brep.face_ids() {
        let face = brep.face(fid);
        match &face.surface {
            Surface::Plane(plane) if plane.frame.z.z.abs() > 0.999 => {
                if let Some(&outer_lp) = face.loops.first()
                    && let Ok(outer) = loop_to_contour(brep, outer_lp)
                    && let Ok(poly) = Polygon::new(outer)
                {
                    polys.push(poly);
                }
            }
            _ => {
                non_horiz_faces.insert(fid);
            }
        }
    }

    // Also include XY projections of non-vertical curved/sloped faces (e.g. outer fillets/chamfers).
    if !non_horiz_faces.is_empty() {
        let bb: Aabb = measure::bbox(brep);
        let lin = (bb.diagonal() * 0.004).clamp(0.05, 0.5);
        let opt = MeshOptions::new(lin, 0.25);
        if let Ok(mesh) = mesh::tessellate(brep, &opt) {
            for (fid, tri_range) in &mesh.faces {
                if !non_horiz_faces.contains(fid) {
                    continue;
                }
                for tri in &mesh.triangles[tri_range.clone()] {
                    let p0 = mesh.positions[tri[0] as usize];
                    let p1 = mesh.positions[tri[1] as usize];
                    let p2 = mesh.positions[tri[2] as usize];
                    // Skip nearly-vertical triangles whose XY area is tiny.
                    let area2 = (p1.x - p0.x) * (p2.y - p0.y) - (p2.x - p0.x) * (p1.y - p0.y);
                    if area2.abs() < 1e-4 {
                        continue;
                    }
                    let c = Contour::new(vec![
                        Point::new(p0.x, p0.y),
                        Point::new(p1.x, p1.y),
                        Point::new(p2.x, p2.y),
                    ]);
                    if let Ok(poly) = Polygon::new(c) {
                        polys.push(poly);
                    }
                }
            }
        }
    }

    if polys.is_empty() {
        return Err("could not extract XY silhouette from solid".into());
    }

    let merged = union(&polys, &[]).map_err(|e| format!("silhouette union failed: {e}"))?;
    merged
        .into_iter()
        .max_by(|a, b| a.area().total_cmp(&b.area()))
        .ok_or_else(|| "empty XY silhouette".into())
}

/// Rasterize the upper envelope of a `springrep::Brep` into a CAM-space `Heightfield`
/// (with `Z = z_cad - stock_top_z`), eroded by 1 cell laterally so vertical wall discretization
/// never produces false-positive gouges while flat floors and raised islands remain exact.
pub fn rasterize_target_heightfield(
    brep: &Brep,
    min_xy: [f64; 2],
    max_xy: [f64; 2],
    res: f64,
    stock_top_z: f64,
    floor_cam_z: f64,
) -> Result<Heightfield, String> {
    let opt = MeshOptions::new((res * 0.4).clamp(0.05, 0.35), 0.2);
    let mesh =
        mesh::tessellate(brep, &opt).map_err(|e| format!("target tessellation failed: {e}"))?;

    let nx = (((max_xy[0] - min_xy[0]) / res).ceil() as usize).max(1);
    let ny = (((max_xy[1] - min_xy[1]) / res).ceil() as usize).max(1);
    // Empty XY regions (outside the part and inside through-holes) have no part material,
    // so set their target floor well below stock bottom so drill tip breakthrough never reads as a gouge.
    let no_part = (floor_cam_z - 100.0) as f32;
    let mut raw_z = vec![no_part; nx * ny];

    for tri in &mesh.triangles {
        let p0 = mesh.positions[tri[0] as usize];
        let p1 = mesh.positions[tri[1] as usize];
        let p2 = mesh.positions[tri[2] as usize];

        let det = (p1.y - p2.y) * (p0.x - p2.x) + (p2.x - p1.x) * (p0.y - p2.y);
        if det.abs() < 1e-10 {
            continue;
        }
        let inv_det = 1.0 / det;

        let tmin_x = p0.x.min(p1.x).min(p2.x);
        let tmax_x = p0.x.max(p1.x).max(p2.x);
        let tmin_y = p0.y.min(p1.y).min(p2.y);
        let tmax_y = p0.y.max(p1.y).max(p2.y);

        let ix0 =
            (((tmin_x - min_xy[0]) / res).floor() as isize).clamp(0, nx as isize - 1) as usize;
        let ix1 = (((tmax_x - min_xy[0]) / res).ceil() as isize).clamp(0, nx as isize - 1) as usize;
        let iy0 =
            (((tmin_y - min_xy[1]) / res).floor() as isize).clamp(0, ny as isize - 1) as usize;
        let iy1 = (((tmax_y - min_xy[1]) / res).ceil() as isize).clamp(0, ny as isize - 1) as usize;

        for iy in iy0..=iy1 {
            let cy = min_xy[1] + (iy as f64 + 0.5) * res;
            for ix in ix0..=ix1 {
                let cx = min_xy[0] + (ix as f64 + 0.5) * res;
                let w0 = ((p1.y - p2.y) * (cx - p2.x) + (p2.x - p1.x) * (cy - p2.y)) * inv_det;
                let w1 = ((p2.y - p0.y) * (cx - p2.x) + (p0.x - p2.x) * (cy - p2.y)) * inv_det;
                let w2 = 1.0 - w0 - w1;
                if w0 >= -1e-5 && w1 >= -1e-5 && w2 >= -1e-5 {
                    let z_cad = w0 * p0.z + w1 * p1.z + w2 * p2.z;
                    let z_cam = (z_cad - stock_top_z) as f32;
                    let cell = &mut raw_z[iy * nx + ix];
                    if z_cam > *cell {
                        *cell = z_cam;
                    }
                }
            }
        }
    }

    // 1-cell 3x3 morphological min-erosion: keeps flat floors & island tops exact while
    // tolerating ±1-cell aliasing on vertical walls and hole boundaries.
    let mut eroded = vec![no_part; nx * ny];
    for iy in 0..ny {
        for ix in 0..nx {
            let mut m = raw_z[iy * nx + ix];
            let x0 = ix.saturating_sub(1);
            let x1 = (ix + 1).min(nx - 1);
            let y0 = iy.saturating_sub(1);
            let y1 = (iy + 1).min(ny - 1);
            for ny_i in y0..=y1 {
                for nx_i in x0..=x1 {
                    m = m.min(raw_z[ny_i * nx + nx_i]);
                }
            }
            eroded[iy * nx + ix] = m;
        }
    }

    Ok(Heightfield::from_cells(min_xy, res, nx, ny, 0.0, eroded))
}

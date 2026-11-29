use std::collections::{BTreeSet, HashMap};

use serde::{Deserialize, Serialize};
use springrep::{
    math::{Aabb, Transform, Vec3},
    measure,
    mesh::{self, MeshOptions},
    step::{self, Instance, Part},
};

use crate::types::SceneItem;

#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct PartMesh {
    pub name: String,
    pub color: String,
    /// Flat xyz vertex positions (duplicated per B-rep face for crisp creases).
    pub positions: Vec<f32>,
    /// Flat xyz smooth per-face vertex normals.
    pub normals: Vec<f32>,
    /// Triangle vertex indices (3 per triangle).
    pub indices: Vec<u32>,
    /// Sampled exact B-rep edge segments `[x0, y0, z0, x1, y1, z1, ...]`.
    pub edge_positions: Vec<f32>,
    /// Label string for each face index referenced by `tri_face_idx`.
    pub face_labels: Vec<String>,
    /// Face label index for each triangle (length == indices.len() / 3).
    pub tri_face_idx: Vec<u32>,
    pub volume: f64,
    pub area: f64,
    pub face_count: usize,
    pub edge_count: usize,
    pub bbox_min: [f64; 3],
    pub bbox_max: [f64; 3],
}

pub fn adaptive_mesh_options(diag: f64, quality: f64) -> MeshOptions {
    let q = quality.clamp(0.25, 4.0);
    let base_lin = if diag > 1e-6 {
        (diag * 0.0012 / q).clamp(0.01, 1.5)
    } else {
        0.05
    };
    let ang = (0.35 / q.sqrt()).clamp(0.12, 0.6);
    MeshOptions::new(base_lin, ang)
}

pub fn tessellate_item(
    item: &SceneItem,
    quality: f64,
    all_face_names: &mut BTreeSet<String>,
) -> Result<PartMesh, String> {
    let brep = item.solid.0.as_ref();
    let bb: Aabb = measure::bbox(brep);
    let diag = bb.diagonal();
    let opt = adaptive_mesh_options(diag, quality);

    let mesh = mesh::tessellate(brep, &opt).map_err(|e| format!("tessellation failed: {e}"))?;

    let mut positions: Vec<f32> = Vec::with_capacity(mesh.triangles.len() * 9);
    let mut normals: Vec<f32> = Vec::with_capacity(mesh.triangles.len() * 9);
    let mut indices: Vec<u32> = Vec::with_capacity(mesh.triangles.len() * 3);
    let mut face_labels: Vec<String> = Vec::with_capacity(mesh.faces.len());
    let mut tri_face_idx: Vec<u32> = Vec::with_capacity(mesh.triangles.len());

    // Build per-face vertex buffers so curved faces get smooth vertex normals
    // while adjacent B-rep faces keep razor-sharp creases.
    for (face_id, tri_range) in &mesh.faces {
        let face = brep.face(*face_id);
        let mut names: Vec<String> = face.names.iter().map(|n| n.to_string()).collect();
        names.sort();
        for n in &names {
            all_face_names.insert(n.clone());
        }
        let label = if names.is_empty() {
            format!("face#{}", face_id.index())
        } else {
            names.join(", ")
        };
        let label_idx = face_labels.len() as u32;
        face_labels.push(label);

        let mut local_map: HashMap<u32, u32> = HashMap::new();
        let mut local_pos: Vec<Vec3> = Vec::new();
        let mut local_nrm: Vec<Vec3> = Vec::new();
        let mut local_tris: Vec<[u32; 3]> = Vec::with_capacity(tri_range.len());

        for tri in &mesh.triangles[tri_range.clone()] {
            let p0 = mesh.positions[tri[0] as usize];
            let p1 = mesh.positions[tri[1] as usize];
            let p2 = mesh.positions[tri[2] as usize];
            let fnrm = (p1 - p0).cross(p2 - p0); // area-weighted normal

            let mut out_tri = [0u32; 3];
            for (k, &orig_v) in tri.iter().enumerate() {
                let lv = *local_map.entry(orig_v).or_insert_with(|| {
                    let idx = local_pos.len() as u32;
                    local_pos.push(mesh.positions[orig_v as usize]);
                    local_nrm.push(Vec3::ZERO);
                    idx
                });
                local_nrm[lv as usize] = local_nrm[lv as usize] + fnrm;
                out_tri[k] = lv;
            }
            local_tris.push(out_tri);
        }

        let base_vertex = (positions.len() / 3) as u32;
        for (p, n) in local_pos.iter().zip(local_nrm.iter()) {
            positions.push(p.x as f32);
            positions.push(p.y as f32);
            positions.push(p.z as f32);
            let unit_n = n.unit().unwrap_or(Vec3::Z);
            normals.push(unit_n.x as f32);
            normals.push(unit_n.y as f32);
            normals.push(unit_n.z as f32);
        }

        for t in local_tris {
            indices.push(base_vertex + t[0]);
            indices.push(base_vertex + t[1]);
            indices.push(base_vertex + t[2]);
            tri_face_idx.push(label_idx);
        }
    }

    // Sample exact B-rep edge curves for crisp CAD edge rendering.
    // Skip seam edges where a closed surface (cylinder, sphere, torus, fillet) meets itself.
    let mut edge_positions: Vec<f32> = Vec::new();
    let mut edge_count = 0usize;
    for eid in brep.edge_ids() {
        let edge = brep.edge(eid);
        let Some(curve) = &edge.curve else {
            continue;
        };
        let uses = brep.edge_uses(eid);
        if uses.len() == 2 && brep.coedge_face(uses[0]) == brep.coedge_face(uses[1]) {
            continue;
        }
        edge_count += 1;
        let params = mesh::edge_params(curve, edge.range.0, edge.range.1, &opt);
        if params.len() < 2 {
            continue;
        }
        for w in params.windows(2) {
            let a = curve.eval(w[0]);
            let b = curve.eval(w[1]);
            edge_positions.push(a.x as f32);
            edge_positions.push(a.y as f32);
            edge_positions.push(a.z as f32);
            edge_positions.push(b.x as f32);
            edge_positions.push(b.y as f32);
            edge_positions.push(b.z as f32);
        }
    }

    let (area, volume) = measure::area_and_volume(brep);
    let (bbox_min, bbox_max) = if bb.is_empty() {
        ([0.0; 3], [0.0; 3])
    } else {
        (bb.min.to_array(), bb.max.to_array())
    };

    Ok(PartMesh {
        name: item.name.clone(),
        color: item.color.clone(),
        positions,
        normals,
        indices,
        edge_positions,
        face_labels,
        tri_face_idx,
        volume,
        area,
        face_count: brep.face_count(),
        edge_count,
        bbox_min,
        bbox_max,
    })
}

fn parse_hex_color(hex: &str) -> Option<[f64; 3]> {
    let s = hex.trim().strip_prefix('#')?;
    if s.len() != 6 {
        return None;
    }
    let r = u8::from_str_radix(&s[0..2], 16).ok()?;
    let g = u8::from_str_radix(&s[2..4], 16).ok()?;
    let b = u8::from_str_radix(&s[4..6], 16).ok()?;
    Some([r as f64 / 255.0, g as f64 / 255.0, b as f64 / 255.0])
}

pub fn export_step_items(items: &[SceneItem]) -> Result<String, String> {
    if items.is_empty() {
        return Err("no solids to export".into());
    }
    if items.len() == 1 {
        return step::write(&items[0].solid.0, &items[0].name)
            .map_err(|e| format!("STEP export failed: {e}"));
    }
    let parts: Vec<Part<'_>> = items
        .iter()
        .map(|it| Part::new(&it.name, &it.solid.0, parse_hex_color(&it.color)))
        .collect();
    let instances: Vec<Instance<'_>> = items
        .iter()
        .enumerate()
        .map(|(i, it)| Instance::new(&it.name, i, Transform::IDENTITY))
        .collect();
    step::write_assembly("codecad_assembly", &parts, &instances)
        .map_err(|e| format!("STEP assembly export failed: {e}"))
}

pub fn export_stl_parts(parts: &[PartMesh]) -> String {
    let mut out = String::from("solid codecad\n");
    for part in parts {
        for tri in part.indices.chunks_exact(3) {
            let i0 = tri[0] as usize * 3;
            let i1 = tri[1] as usize * 3;
            let i2 = tri[2] as usize * 3;
            let p0 = [
                part.positions[i0],
                part.positions[i0 + 1],
                part.positions[i0 + 2],
            ];
            let p1 = [
                part.positions[i1],
                part.positions[i1 + 1],
                part.positions[i1 + 2],
            ];
            let p2 = [
                part.positions[i2],
                part.positions[i2 + 1],
                part.positions[i2 + 2],
            ];
            let u = [p1[0] - p0[0], p1[1] - p0[1], p1[2] - p0[2]];
            let v = [p2[0] - p0[0], p2[1] - p0[1], p2[2] - p0[2]];
            let nx = u[1] * v[2] - u[2] * v[1];
            let ny = u[2] * v[0] - u[0] * v[2];
            let nz = u[0] * v[1] - u[1] * v[0];
            let len = (nx * nx + ny * ny + nz * nz).sqrt().max(1e-12);
            out.push_str(&format!(
                "  facet normal {:.6e} {:.6e} {:.6e}\n    outer loop\n      vertex {:.6e} {:.6e} {:.6e}\n      vertex {:.6e} {:.6e} {:.6e}\n      vertex {:.6e} {:.6e} {:.6e}\n    endloop\n  endfacet\n",
                nx / len, ny / len, nz / len,
                p0[0], p0[1], p0[2],
                p1[0], p1[1], p1[2],
                p2[0], p2[1], p2[2],
            ));
        }
    }
    out.push_str("endsolid codecad\n");
    out
}

use serde::{Deserialize, Serialize};

#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct ExampleScript {
    pub id: &'static str,
    pub title: &'static str,
    pub description: &'static str,
    pub code: &'static str,
}

pub const EXAMPLES: &[ExampleScript] = &[
    ExampleScript {
        id: "flanged_tube",
        title: "Flanged Tube (Spool)",
        description: "The springrep homepage hero part — dual flanges, root fillets & 12 bolt holes",
        code: r##"// Flanged Tube (springrep landing page hero part)
// Tip: hover any 3D face to inspect its springrep name,
// and click a face to insert its name at your cursor!

let len    = 56.0; // [30..100, 2] mm
let flange = 6.0;  // [3..12, 0.5] mm
let bore_d = 21.0; // [10..24, 0.5] mm
let fillet_r = 4.0; // [1..8, 0.5] mm
let n_bolts = 6;   // [3..10, 1]
let top_z  = len - flange;

fn disc(d, z, h, tag) {
    circle(d).extrude(xy().translate(0, 0, z), h, tag)
}

// 1. Bottom flange + central tube + top flange
let body = disc(64, 0, flange, "base")
         + disc(28, flange, top_z - flange, "tube")
         + disc(64, top_z, flange, "top");

// 2. Fillet both tube-to-flange roots
let body = body.fillet(
    [["base.end", "tube.side"], ["top.start", "tube.side"]],
    fillet_r,
    "root"
);

// 3. Cut the central bore through the spool
let body = body - disc(bore_d, -1, len + 2, "bore");

// 4. Cut bolt holes on each flange at R = 24.5 mm
let holes = [];
for z in [-1.0, top_z - 1.0] {
    for i in 0..n_bolts {
        let a = deg(i * (360.0 / n_bolts));
        let x = 24.5 * a.cos();
        let y = 24.5 * a.sin();
        holes.push(
            circle_at(x, y, 6.6).extrude(xy().translate(0, 0, z), flange + 2, "bolt")
        );
    }
}
let body = diff_all(body, holes);

// 5. Chamfer both ends of the bore
let part = body.chamfer(
    [["base.start", "bore.side"], ["top.end", "bore.side"]],
    1.5,
    "lead"
);

print(`Volume: ${part.volume()} mm³`);
print(`Faces:  ${part.face_count()}`);

part
"##,
    },
    ExampleScript {
        id: "bracket",
        title: "Filleted Bracket",
        description: "Rounded plate, central bore, mounting holes & named-edge fillets",
        code: r##"// Parametric Mounting Bracket
// Tip: hover any 3D face to inspect its springrep name,
// and click a face to insert its name at your cursor!

let width   = 68.0; // [45..110, 2] mm
let depth   = 44.0; // [36..80, 2] mm
let thick   = 8.0;  // [4..18, 0.5] mm
let bore_d  = 22.0; // [10..30, 1] mm
let corner  = 6.0;  // [1..14, 0.5] mm

// Base plate from a rounded rectangle profile
let plate = rounded_rect(width, depth, corner).extrude(thick, "plate");

// Central bore (cutting slightly past top & bottom)
let below = xy().translate(0, 0, -1);
let bore  = circle(bore_d).extrude(below, thick + 2, "bore");

// 4 corner mounting holes using a Rhai loop
let holes = [];
let hx = width / 2.0 - 9.0;
let hy = depth / 2.0 - 9.0;
for sx in [-1, 1] {
    for sy in [-1, 1] {
        let hole = circle(5.5)
            .extrude(below, thick + 2, "mount")
            .translate(sx * hx, sy * hy, 0);
        holes.push(hole);
    }
}

// Raised boss collar around the bore
let boss = circle(bore_d + 10.0)
    .with_hole(circle(bore_d))
    .extrude(xy().translate(0, 0, thick), 5.0, "boss");

// Combine with exact B-rep booleans & named-edge fillets
let part = diff_all(plate + boss, [bore] + holes)
    .fillet(["boss.end", "boss.side"], 1.5, "boss_round")
    .fillet(["plate.end", "boss.side"], 2.0, "neck")
    .chamfer(["plate.start", "bore.side"], 1.2, "lead_in");

print(`Volume: ${part.volume()} mm³`);
print(`Faces:  ${part.face_count()}`);

part
"##,
    },
    ExampleScript {
        id: "enclosure",
        title: "Shelled Enclosure",
        description: "Hollowed housing with internal standoffs and color-coded lid",
        code: r##"// Two-Part Electronics Enclosure
// Uses shell(), named face selection, and multi-part show()

let w    = 72.0; // [50..120, 2] mm
let d    = 50.0; // [36..90, 2] mm
let h    = 24.0; // [14..50, 1] mm
let wall = 2.5;  // [1.5..5.0, 0.25] mm

// Outer body shelled inward through its top face ("body.end")
let body = rounded_rect(w, d, 7.0)
    .extrude(h, "body")
    .shell("body.end", wall, "cavity");

// Side USB cutout on the +X wall
let port_frame = yz().translate(w / 2.0 - wall - 2.0, 0, 10.0);
let usb = rounded_rect(12.0, 6.5, 2.0).extrude(port_frame, wall + 6.0, "usb");
let body = body - usb;

// 4 internal PCB standoffs
let bosses = [];
for sx in [-1, 1] {
    for sy in [-1, 1] {
        let post = cylinder(3.6, 8.0, "post")
            .translate(sx * (w / 2.0 - 9.0), sy * (d / 2.0 - 9.0), wall);
        bosses.push(post);
    }
}
let base = union_all([body] + bosses);

// Floating lid above the enclosure to show multi-part assembly
let lid_plate = rounded_rect(w, d, 7.0).extrude(3.0, "lid");
let lid_lip   = rounded_rect(w - 2.0 * wall - 0.6, d - 2.0 * wall - 0.6, 4.5)
    .with_hole(rounded_rect(w - 2.0 * wall - 4.0, d - 2.0 * wall - 4.0, 3.0))
    .extrude(xy().translate(0, 0, -2.5), 2.5, "lip");
let lid = (lid_plate + lid_lip).translate(0, 0, h + 10.0);

show_named(base, "enclosure_base", "#4b8ec8");
show_named(lid,  "enclosure_lid",  "#e08b49");
"##,
    },
    ExampleScript {
        id: "loft_nozzle",
        title: "Lofted Nozzle",
        description: "Smooth multi-section B-spline loft hollowed with shell()",
        code: r##"// Smooth Multi-Section Lofted Nozzle
// Blends a square flange into a circular throat and flared outlet

let outer = loft([
    section(rounded_rect(44, 44, 8), xy()),
    section(circle(26),              xy().translate(0, 0, 26)),
    section(circle(20),              xy().translate(0, 0, 44)),
    section(circle(32),              xy().translate(0, 0, 64)),
], "outer");

let inner = loft([
    section(rounded_rect(38, 38, 6), xy().translate(0, 0, -1)),
    section(circle(21),              xy().translate(0, 0, 26)),
    section(circle(15.5),            xy().translate(0, 0, 44)),
    section(circle(27.5),            xy().translate(0, 0, 65)),
], "inner");

let nozzle = outer - inner;

// Add a mounting flange at the base
let flange = rounded_rect(58, 58, 9)
    .with_hole(rounded_rect(38, 38, 6))
    .extrude(5.0, "flange");

let holes = [];
for sx in [-1, 1] {
    for sy in [-1, 1] {
        holes.push(
            cylinder(2.6, 8.0, "bolt")
                .translate(sx * 22.0, sy * 22.0, -1.0)
        );
    }
}

let part = diff_all(nozzle + flange, holes);
print(`Exact volume: ${part.volume()} mm³`);
part
"##,
    },
    ExampleScript {
        id: "helix_pipe",
        title: "Helical Spring & Pipe",
        description: "Exact helical sweep + multi-leg bent pipe showcase",
        code: r##"// Exact Helical Coil Spring + Bent Pipe Assembly
// Both swept from analytic profiles along exact 3D paths

// 1. Helical spring: circle on XZ plane offset by coil radius
let coil_r = 16.0; // [10..28, 1] mm
let wire_d = 4.2;  // [2.0..6.5, 0.2] mm
let pitch  = 9.0;  // [6..16, 0.5] mm
let turns  = 4.5;  // [1.5..8.0, 0.5]
let spring_frame = xz().translate(coil_r, 0, 0);
let spring = circle(wire_d)
    .helix(spring_frame, [0, 0, 0], [0, 0, 1], pitch, turns, "spring");

// 2. Bent pipe swept along straight + arc legs
let pipe_profile = circle(10.0).with_hole(circle(6.8));
let pipe = pipe_profile.sweep_legs(
    xy().translate(-36, 0, 0),
    [
        leg_line(22),
        leg_arc(14, 90, [0, 1, 0]),
        leg_line(20),
        leg_arc(12, 90, [0, 0, 1]),
        leg_line(18),
    ],
    "pipe"
);

show_named(spring, "coil_spring", "#d4b44a");
show_named(pipe,   "bent_pipe",   "#58b38a");
"##,
    },
    ExampleScript {
        id: "hub_assembly",
        title: "Flanged Rotor Hub",
        description: "Polar loops, revolved profile, keyway & colored assembly",
        code: r##"// Parametric Rotor Hub & Shaft Assembly
// Demonstrates sketch(), revolve(), polar loops, and show_named()

// Revolved stepped hub profile in the XZ plane
let hub_profile = sketch()
    .move_to(8, 0)
    .line_to(32, 0,  "bottom")
    .line_to(32, 8,  "flange_od")
    .line_to(18, 10, "taper")
    .line_to(18, 26, "boss_od")
    .line_to(8,  26, "top")
    .close();

let hub = hub_profile.revolve(xz(), [0, 0, 0], [0, 0, 1], 360, "hub");

// Keyway slot in the bore + 6 bolt holes on a 25 mm pitch radius
let cutters = [
    block(4.5, 4.5, 30.0, "keyway").translate(0, 8.5, -2)
];

let n_bolts = 6;    // [3..10, 1]
let pcd_r   = 25.0; // [21..28, 0.5] mm
for i in 0..n_bolts {
    let angle = i * (360.0 / n_bolts);
    let bolt = cylinder(2.6, 14.0, "bolt")
        .translate(pcd_r, 0, -2)
        .rotate_z(angle);
    cutters.push(bolt);
}

let hub = diff_all(hub, cutters);

// Matching steel shaft passing through the hub
let shaft = cylinder(7.9, 46.0, "shaft")
    .translate(0, 0, -10)
    .chamfer(["shaft.end", "shaft.side"], 1.2, "tip");

show_named(hub,   "rotor_hub",   "#5b9bd5");
show_named(shaft, "drive_shaft", "#c96b8c");
"##,
    },
    ExampleScript {
        id: "brick",
        title: "Parametric Brick",
        description: "Interlocking 8 mm pitch brick with conditional bottom anti-stud tubes",
        code: r##"// Parametric Interlocking Brick (authentic 8 mm pitch)
// Try dragging studs_x / studs_y down to 1 in the Parameters tab,
// or flip on Section to inspect the hollow underside and anti-stud tubes!

let studs_x = 4; // [1..8, 1]
let studs_y = 2; // [1..6, 1]
let plates  = 3; // [1..6, 1] (1 = flat plate, 3 = standard brick)

// Standard brick dimensions (mm)
let pitch     = 8.0;
let clearance = 0.2;  // 0.1 mm per side
let wall      = 1.5;
let top_wall  = 1.2;
let stud_d    = 4.8;
let stud_h    = 1.7;
let tube_od   = 6.51; // tangentially grips 4 diagonal studs
let tube_id   = 4.8;

let w = studs_x * pitch - clearance;
let d = studs_y * pitch - clearance;
let h = plates * 3.2;

// 1. Hollow outer shell (open at Z = 0)
let outer  = rect(w, d).extrude(h, "outer");
let cavity = rect(w - 2.0 * wall, d - 2.0 * wall)
    .extrude(xy().translate(0, 0, -1.0), h - top_wall + 1.0, "cavity");
let shell  = outer - cavity;

// Collect parts to union in one exact B-rep pass
let parts = [shell];

// 2. Top studs (embedded 0.4 mm into roof for a clean union)
let stud_prof = circle(stud_d);
for ix in 0..studs_x {
    for iy in 0..studs_y {
        let x = (ix - (studs_x - 1) / 2.0) * pitch;
        let y = (iy - (studs_y - 1) / 2.0) * pitch;
        parts.push(
            stud_prof.extrude(xy().translate(x, y, h - 0.4), stud_h + 0.4, "stud")
        );
    }
}

// 3. Bottom anti-stud tubes — only when BOTH sides are > 1
//    (1x1, 1x5, 5x1 -> 0 tubes; 2x2 -> 1; 2x3 -> 2; 2x4 -> 3)
if studs_x > 1 && studs_y > 1 {
    let tube_prof = circle(tube_od).with_hole(circle(tube_id));
    let tube_h = h - top_wall + 0.4;
    for ix in 0..(studs_x - 1) {
        for iy in 0..(studs_y - 1) {
            let x = (ix - (studs_x - 2) / 2.0) * pitch;
            let y = (iy - (studs_y - 2) / 2.0) * pitch;
            parts.push(
                tube_prof.extrude(xy().translate(x, y, 0.0), tube_h, "tube")
            );
        }
    }
}

let brick = union_all(parts);
show_named(brick, `brick_${studs_x}x${studs_y}`, "#d93829");
"##,
    },
];

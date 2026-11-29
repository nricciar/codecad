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
        title: "[CAM] Shell Enclosure",
        description: "3-setup CNC workflow using Tool Library: Box Top Cavity, Box Side USB Cutout & Flipped Lid",
        code: r##"// [CAM] Shell Enclosure
// Uses the central Tool Library (tool(1), tool(2), tool(3)) and defines 3 CAM setups:
//   Setup 1: Box — Top Cavity (stepped adaptive clearing around 4 PCB standoffs)
//   Setup 2: Box — Side USB Cutout (rotated 90 deg on its side!)
//   Setup 3: Lid — Underside Mating Lip (flipped 180 deg!)
// Switch to CAM View to inspect, simulate, and export G-code for each setup!

let w      = 72.0; // [56..110, 2] mm
let d      = 50.0; // [42..80, 2] mm
let h      = 22.0; // [16..30, 1] mm
let wall   = 3.0;  // [2.0..5.0, 0.5] mm
let post_h = 8.0;  // [4..12, 1] mm
let usb_z  = 11.0; // [7..16, 0.5] mm

// 1. CAD Assembly: Shelled Base + 4 PCB Standoffs + Side USB Port + Interlocking Lid
let body = rounded_rect(w, d, 7.0)
    .extrude(h, "body")
    .shell("body.end", wall, "cavity");

let port_frame = yz().translate(w / 2.0 - wall - 2.0, 0, usb_z);
let usb = rounded_rect(12.0, 6.5, 2.0).extrude(port_frame, wall + 6.0, "usb");
let body = body - usb;

let bosses = [];
for sx in [-1, 1] {
    for sy in [-1, 1] {
        let post = cylinder(4.0, post_h, "post")
            .translate(sx * (w / 2.0 - 11.0), sy * (d / 2.0 - 11.0), wall);
        bosses.push(post);
    }
}
let base = union_all([body] + bosses);

let lip_w = w - 2.0 * wall - 0.6;
let lip_d = d - 2.0 * wall - 0.6;
let lip_in_w = lip_w - 6.0;
let lip_in_d = lip_d - 6.0;
let lid_plate = rounded_rect(w, d, 7.0).extrude(3.0, "lid");
let lid_lip = rounded_rect(lip_w, lip_d, 3.8)
    .with_hole(rounded_rect(lip_in_w, lip_in_d, 2.5))
    .extrude(xy().translate(0, 0, -2.5), 2.5, "lip");
let lid_local = lid_plate + lid_lip;

// Show exploded 2-part assembly in CAD View
show_named(base, "enclosure_base", "#4b8ec8");
show_named(lid_local.translate(0, 0, h + 10.0), "enclosure_lid", "#e08b49");

// 2. Pull reusable tools from the central Tool Library (edit anytime via Top Bar -> Tools)
let em6 = tool(1); // T1: 6mm Flat (26 mm flute)
let em4 = tool(2); // T2: 4mm Long Flat (26 mm flute — fits between standoffs & wall)
let em3 = tool(3); // T3: 3mm Flat (for R2 USB port corners)

// =========================================================================
// Setup 1: Box — Top Cavity (clears upper cavity, then around 4 standoff islands)
// =========================================================================
let s1 = cam_job(base, #{
    name: "Box — Top Cavity",
    stock_margin: 4.0,
    stock_top: 1.0,
    clearance: 10.0,
    retract: 2.0,
    origin: "center",
    post: "grbl",
});
s1.face(em6, #{ stepdown: 1.0, overlap: 0.35 });
// Clear upper cavity down to the top of the 4 PCB standoffs
s1.pocket(em6, rounded_rect(w - 2.0 * wall, d - 2.0 * wall, 4.0), #{
    name: "Upper Cavity (to Standoffs)",
    depth: (h - (wall + post_h)) + 1.0,
    stepdown: 4.0,
    engagement: 2.0,
    plunge: "helix",
});
// Clear lower cavity around all 4 raised standoff islands down to floor
s1.pocket(em4, "cavity.inner", #{
    name: "Lower Cavity (Around Standoffs)",
    stepdown: 4.0,
    engagement: 1.4,
    plunge: "helix",
});
s1.profile(em6, "silhouette", #{
    name: "Outer Box Contour",
    side: "outside",
    stepdown: 5.5,
    stepover: 3.0,
    lead_in: 2.0,
    lead_out: 2.0,
});
show_cam(s1);

// =========================================================================
// Setup 2: Box — Side USB Cutout (re-fixtured on its side, +X wall facing +Z)
// =========================================================================
let base_usb = base.rotate_y(-90);
let s2 = cam_job(base_usb, #{
    name: "Box — Side USB Cutout",
    stock_margin: 0.0,
    stock_top: 0.0,
    clearance: 10.0,
    retract: 2.0,
    origin: "center",
    post: "grbl",
});
// rotate_y(-90) maps old Z -> -X and old Y -> +Y, so USB center is (-usb_z, 0)
s2.pocket(em3, rounded_rect_at(-usb_z, 0.0, 6.5, 12.0, 2.0), #{
    name: "USB Port Cutout",
    depth: wall + 1.0,
    stepdown: 2.0,
    plunge: "helix",
});
show_cam(s2);

// =========================================================================
// Setup 3: Lid — Underside Mating Lip (flipped 180 deg, lip facing +Z)
// =========================================================================
let lid_cam = lid_local.rotate_x(180);
let s3 = cam_job(lid_cam, #{
    name: "Lid — Underside Lip",
    stock_margin: 4.0,
    stock_top: 1.0,
    clearance: 10.0,
    retract: 2.0,
    origin: "center",
    post: "grbl",
});
s3.face(em6, #{ stepdown: 1.0, overlap: 0.35 });
// Pocket inside the mating lip down to the lid plate underside
s3.pocket(em4, rounded_rect(lip_in_w, lip_in_d, 2.5), #{
    name: "Inner Lip Recess",
    depth: 3.5,
    stepdown: 2.0,
    engagement: 1.4,
    plunge: "helix",
});
// Step-clear outside the mating lip down to the lid flange shoulder
s3.profile(em4, rounded_rect(lip_w, lip_d, 3.8), #{
    name: "Outer Lip Step",
    side: "outside",
    depth: 3.5,
    stepdown: 2.0,
    stepover: 2.0,
    lead_in: 1.5,
    lead_out: 1.5,
});
// Cut full outer lid silhouette
s3.profile(em6, "silhouette", #{
    name: "Outer Lid Contour",
    side: "outside",
    stepdown: 3.5,
    stepover: 3.0,
    lead_in: 2.0,
    lead_out: 2.0,
});
show_cam(s3);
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
    ExampleScript {
        id: "cam_fixture_plate",
        title: "[CAM] Pocketed Fixture Plate",
        description: "2.5D CNC workflow: face stock, adaptive pocket, peck-drill holes, contour & chamfer",
        code: r##"// [CAM] Pocketed Fixture Plate
// Switch to CAM View (top bar) to simulate subtractive milling & export G-code!

let width   = 76.0; // [56..110, 2] mm
let depth   = 52.0; // [40..80, 2] mm
let thick   = 10.0; // [6..18, 1] mm
let pock_d  = 5.0;  // [2..10, 0.5] mm
let corner  = 6.0;  // [2..12, 1] mm

// 1. Exact B-rep CAD part
let plate  = rounded_rect(width, depth, corner).extrude(thick, "plate");
let pocket = rounded_rect(width - 30.0, depth - 24.0, 5.0)
    .extrude(xy().translate(0, 0, thick - pock_d), pock_d + 1.0, "pocket");

let holes = [];
let hx = width / 2.0 - 8.5;
let hy = depth / 2.0 - 8.5;
for sx in [-1, 1] {
    for sy in [-1, 1] {
        holes.push(
            circle_at(sx * hx, sy * hy, 5.2)
                .extrude(xy().translate(0, 0, -1.0), thick + 2.0, "mount")
        );
    }
}

let top_edges = [];
for s in ["bottom", "br", "right", "tr", "top", "tl", "left", "bl"] {
    top_edges.push(["plate.end", `plate.${s}`]);
}
let part = diff_all(plate - pocket, holes)
    .chamfer(top_edges, 0.8, "bevel");
show_named(part, "fixture_plate", "#5b9bd5");

// 2. Code-first 3-axis CAM operations (parametric with the CAD part!)
let em6   = end_mill(6.0, #{ rpm: 12000, feed: 950, plunge: 300 });
let drill = drill_bit(5.2, #{ rpm: 4500, feed: 240 });
let cham  = chamfer_mill(6.0, 90, #{ rpm: 12000, feed: 650 });

let job = cam_job(part, #{
    name: "Fixture Plate",
    stock_margin: 4.0,
    stock_top: 1.0,
    clearance: 10.0,
    retract: 2.0,
    origin: "center",
    post: "grbl",
});

// Face extra 1 mm off the billet top
job.face(em6, #{ stepdown: 1.0, overlap: 0.35 });

// Clear the recessed pocket with 2D adaptive engagement-capped clearing
job.pocket(em6, "pocket.start", #{
    stepdown: 2.5,
    engagement: 1.8,
    plunge: "helix",
});

// Peck-drill all 4 mounting holes matched automatically by face tag
job.drill(drill, "mount.side", #{ peck: 3.5 });

// Rough + finish outer rounded perimeter to full part depth
job.profile(em6, "silhouette", #{
    side: "outside",
    stepdown: 3.5,
    stepover: 2.5,
    lead_in: 2.0,
    lead_out: 2.0,
});

// Cut the 0.8 mm 45-deg top edge chamfer
job.chamfer(cham, "silhouette", #{ width: 0.8, side: "outside" });

show_cam(job);
"##,
    },
    ExampleScript {
        id: "cam_adaptive_housing",
        title: "[CAM] Adaptive Island Housing",
        description: "Island-aware 2D adaptive clearing around a central boss, helical bore & outer contour",
        code: r##"// [CAM] Adaptive Island Housing
// Showcases island-aware 2D engagement-steered adaptive clearing in CAM View!

let w      = 84.0; // [68..110, 2] mm
let d      = 64.0; // [52..90, 2] mm
let thick  = 12.0; // [8..18, 1] mm
let wall   = 8.0;  // [6..14, 1] mm
let boss_d = 22.0; // [14..30, 1] mm
let bore_d = 10.0; // [6..14, 1] mm
let cav_d  = 7.0;  // [3..10, 0.5] mm

// 1. CAD housing with recessed cavity, raised central boss island & holes
let body   = rounded_rect(w, d, 8.0).extrude(thick, "housing");
let cavity = rounded_rect(w - 2.0 * wall, d - 2.0 * wall, 5.0)
    .with_hole(circle(boss_d))
    .extrude(xy().translate(0, 0, thick - cav_d), cav_d + 1.0, "cavity");
let bore   = circle(bore_d).extrude(xy().translate(0, 0, -1.0), thick + 2.0, "bore");

let bolts = [];
let bx = w / 2.0 - 4.5;
let by = d / 2.0 - 4.5;
for sx in [-1, 1] {
    for sy in [-1, 1] {
        bolts.push(
            circle_at(sx * bx, sy * by, 4.2)
                .extrude(xy().translate(0, 0, -1.0), thick + 2.0, "bolt")
        );
    }
}

let part = diff_all(body - cavity - bore, bolts);
show_named(part, "adaptive_housing", "#58b38a");

// 2. CAM plan: face -> adaptive clearing around island -> helical bore -> drill -> profile
let em6   = end_mill(6.0, #{ rpm: 14000, feed: 1100, plunge: 320 });
let em4   = end_mill(4.0, #{ rpm: 16000, feed: 850, plunge: 250, flute_len: 16.0 });
let drill = drill_bit(4.2, #{ rpm: 5000, feed: 220 });

let job = cam_job(part, #{
    name: "Adaptive Island Housing",
    stock_margin: 4.0,
    stock_top: 1.0,
    clearance: 10.0,
    retract: 2.0,
    origin: "center",
    post: "grbl",
});

job.face(em6, #{ stepdown: 1.0, overlap: 0.35 });

// Automatically preserves the raised central boss as an island!
job.pocket(em6, "cavity.start", #{
    stepdown: 3.5,
    engagement: 1.8,
    plunge: "helix",
});

// Clear the central through-bore with a smaller 4 mm end mill
job.pocket(em4, circle(bore_d), #{
    name: "Center Through-Bore",
    depth: thick + 1.0,
    stepdown: 3.0,
    plunge: "helix",
});

job.drill(drill, "bolt.side", #{ peck: 4.0 });

job.profile(em6, "silhouette", #{
    side: "outside",
    stepdown: 4.0,
    stepover: 3.0,
    lead_in: 2.0,
    lead_out: 2.0,
});

show_cam(job);
"##,
    },
    ExampleScript {
        id: "cam_motor_mount",
        title: "[CAM] NEMA-23 Motor Mount",
        description: "Multi-tool stepped pocket, pilot bore, M5 bolt pattern & chamfered outer contour",
        code: r##"// [CAM] NEMA-23 Stepper Motor Mount
// Demonstrates multi-tool CAM, stepped circular pockets, and automatic through-hole handling!

let size    = 64.0;  // [58..80, 2] mm
let thick   = 10.0;  // [6..16, 1] mm
let pilot_d = 38.2;  // [30..44, 0.2] mm
let pilot_z = 3.5;   // [2..6, 0.5] mm
let shaft_d = 22.0;  // [14..28, 1] mm
let bolt_sp = 47.14; // NEMA-23 standard bolt spacing

// 1. CAD motor mount plate
let plate = rounded_rect(size, size, 6.0).extrude(thick, "plate");
let pilot = circle(pilot_d)
    .extrude(xy().translate(0, 0, thick - pilot_z), pilot_z + 1.0, "pilot");
let shaft = circle(shaft_d)
    .extrude(xy().translate(0, 0, -1.0), thick + 2.0, "shaft");

let bolts = [];
let half = bolt_sp / 2.0;
for sx in [-1, 1] {
    for sy in [-1, 1] {
        bolts.push(
            circle_at(sx * half, sy * half, 5.5)
                .extrude(xy().translate(0, 0, -1.0), thick + 2.0, "m5")
        );
    }
}

let top_edges = [];
for s in ["bottom", "br", "right", "tr", "top", "tl", "left", "bl"] {
    top_edges.push(["plate.end", `plate.${s}`]);
}
let part = diff_all(plate - pilot - shaft, bolts)
    .chamfer(top_edges, 0.8, "bevel");
show_named(part, "nema23_mount", "#e08b49");

// 2. Multi-tool CAM setup (T1: 6 mm end mill, T2: 5.5 mm drill, T3: 90-deg chamfer mill)
let em6   = end_mill(6.0, #{ rpm: 12000, feed: 950, plunge: 300 });
let drill = drill_bit(5.5, #{ rpm: 4200, feed: 240 });
let cham  = chamfer_mill(6.0, 90, #{ rpm: 12000, feed: 600 });

let job = cam_job(part, #{
    name: "NEMA-23 Mount",
    stock_margin: 4.0,
    stock_top: 1.0,
    clearance: 10.0,
    retract: 2.0,
    origin: "center",
    post: "linuxcnc",
});

job.face(em6, #{ stepdown: 1.0, overlap: 0.35 });

// Pilot recess: B-rep bridge detects that the inner shaft bore goes DOWN,
// so it clears cleanly across it without leaving a fake island!
job.pocket(em6, "pilot.start", #{
    name: "NEMA-23 Pilot Recess",
    stepdown: 2.25,
    engagement: 1.8,
    plunge: "helix",
});

// Central shaft through-bore
job.pocket(em6, circle(shaft_d), #{
    name: "Shaft Through-Bore",
    depth: thick + 1.0,
    stepdown: 3.0,
    engagement: 1.8,
    plunge: "helix",
});

// Peck-drill 4x M5 mounting holes
job.drill(drill, "m5.side", #{ peck: 3.5 });

// Contour outer profile
job.profile(em6, "silhouette", #{
    side: "outside",
    stepdown: 3.5,
    stepover: 3.0,
    lead_in: 2.0,
    lead_out: 2.0,
});

// Chamfer outer top edge
job.chamfer(cham, "silhouette", #{ width: 0.8, side: "outside" });

show_cam(job);
"##,
    },
];

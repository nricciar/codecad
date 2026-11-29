use cam_model::{CutDir, Tool, ToolKind};
use rhai::Map;
use serde::{Deserialize, Serialize};

use crate::{
    cam::CadCamTool,
    types::{RhaiResult, cad_err, to_f64},
};

/// A reusable tool definition stored in CodeCAD's central tool library (persisted in localStorage
/// and referenced from Rhai via `tool(1)` or `tool("6mm Flat")`).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct ToolLibraryEntry {
    /// Tool number (`T1`, `T2`, ...).
    pub number: u32,
    /// Human-readable label (also usable in `tool("name")`).
    pub name: String,
    /// `"end_mill" | "ball_mill" | "bull_mill" | "drill" | "chamfer_mill" | "face_mill" | "v_bit"`
    pub kind: String,
    /// Cutting diameter, mm.
    pub diameter: f64,
    /// Cutting flute length (length of cut), mm.
    pub flute_length: f64,
    /// Overall stickout length below holder, mm.
    pub length: f64,
    /// Shank diameter, mm.
    #[serde(default)]
    pub shank_diameter: f64,
    /// Flute count.
    #[serde(default = "default_flutes")]
    pub flutes: u32,
    /// Corner radius for `bull_mill`, mm.
    #[serde(default)]
    pub corner_radius: f64,
    /// Included angle for `drill`, `chamfer_mill`, or `v_bit`, degrees.
    #[serde(default = "default_angle")]
    pub angle_deg: f64,
    /// Flat tip diameter for `chamfer_mill`, mm.
    #[serde(default)]
    pub tip_diameter: f64,
    /// Rounded tip radius for `v_bit`, mm.
    #[serde(default)]
    pub tip_radius: f64,
    /// Default spindle speed, RPM.
    pub nominal_rpm: f64,
    /// Default cutting feed, mm/min.
    pub nominal_feed: f64,
    /// Default plunge feed, mm/min.
    pub nominal_plunge_feed: f64,
}

fn default_flutes() -> u32 {
    3
}

fn default_angle() -> f64 {
    90.0
}

impl ToolLibraryEntry {
    pub fn kind_display(&self) -> &'static str {
        match self.kind.as_str() {
            "end_mill" => "Flat End Mill",
            "ball_mill" => "Ball Nose",
            "bull_mill" => "Bull Nose",
            "drill" => "Twist Drill",
            "chamfer_mill" => "Chamfer Mill",
            "face_mill" => "Face Mill",
            "v_bit" => "V-Bit",
            _ => "End Mill",
        }
    }

    pub fn to_cam_tool(&self, overrides: Option<&Map>) -> RhaiResult<CadCamTool> {
        if !(self.diameter.is_finite() && self.diameter > 0.0) {
            return Err(cad_err(format!(
                "tool T{} ('{}') has invalid diameter {}",
                self.number, self.name, self.diameter
            )));
        }
        let kind = match self.kind.as_str() {
            "ball_mill" => ToolKind::BallMill,
            "bull_mill" => ToolKind::BullNose {
                corner_radius: self.corner_radius.clamp(0.05, self.diameter * 0.5),
            },
            "drill" => ToolKind::Drill {
                point_angle_deg: if self.angle_deg > 10.0 {
                    self.angle_deg
                } else {
                    118.0
                },
            },
            "chamfer_mill" => ToolKind::ChamferMill {
                included_angle_deg: if self.angle_deg > 10.0 {
                    self.angle_deg
                } else {
                    90.0
                },
                tip_diameter: self.tip_diameter.max(0.0),
            },
            "face_mill" => ToolKind::FaceMill,
            "v_bit" => ToolKind::VBit {
                included_angle_deg: if self.angle_deg > 10.0 {
                    self.angle_deg
                } else {
                    60.0
                },
                tip_radius: self.tip_radius.max(0.0),
            },
            _ => ToolKind::EndMill,
        };

        let flute_len = if self.flute_length > 0.0 {
            self.flute_length
        } else {
            (self.diameter * 3.0).max(12.0)
        };
        let total_len = self.length.max(flute_len + 10.0);
        let shank = if self.shank_diameter > 0.0 {
            self.shank_diameter
        } else {
            self.diameter
        };

        let mut tool = Tool {
            number: self.number,
            diameter: self.diameter,
            length: total_len,
            flute_length: flute_len,
            shank_diameter: shank,
            neck_length: 0.0,
            neck_diameter: 0.0,
            flutes: self.flutes.max(1),
            cutting_direction: CutDir::Up,
            nominal_rpm: self.nominal_rpm.max(0.0),
            nominal_feed: self.nominal_feed.max(1.0),
            nominal_plunge_feed: self.nominal_plunge_feed.max(1.0),
            kind,
        };

        if let Some(m) = overrides {
            let opt_f = |k: &str| -> RhaiResult<Option<f64>> {
                match m.get(k) {
                    None => Ok(None),
                    Some(v) if v.is_unit() => Ok(None),
                    Some(v) => Ok(Some(to_f64(v.clone())?)),
                }
            };
            if let Some(v) = opt_f("number")? {
                tool.number = v.max(0.0).round() as u32;
            }
            if let Some(v) = opt_f("flute_len")?.or(opt_f("flute_length")?) {
                if v > 0.0 {
                    tool.flute_length = v;
                    tool.length = tool.length.max(v + 10.0);
                }
            }
            if let Some(v) = opt_f("length")? {
                if v > 0.0 {
                    tool.length = v;
                }
            }
            if let Some(v) = opt_f("rpm")? {
                tool.nominal_rpm = v.max(0.0);
            }
            if let Some(v) = opt_f("feed")? {
                tool.nominal_feed = v.max(1.0);
            }
            if let Some(v) = opt_f("plunge")?.or(opt_f("plunge_feed")?) {
                tool.nominal_plunge_feed = v.max(1.0);
            }
        }

        Ok(CadCamTool { tool })
    }
}

/// Starter tool library shipped with CodeCAD (editable in the Tool Library modal and saved to localStorage).
pub fn default_tool_library() -> Vec<ToolLibraryEntry> {
    vec![
        ToolLibraryEntry {
            number: 1,
            name: "6mm Flat".into(),
            kind: "end_mill".into(),
            diameter: 6.0,
            flute_length: 26.0,
            length: 48.0,
            shank_diameter: 6.0,
            flutes: 3,
            corner_radius: 0.0,
            angle_deg: 90.0,
            tip_diameter: 0.0,
            tip_radius: 0.0,
            nominal_rpm: 12000.0,
            nominal_feed: 950.0,
            nominal_plunge_feed: 300.0,
        },
        ToolLibraryEntry {
            number: 2,
            name: "4mm Long Flat".into(),
            kind: "end_mill".into(),
            diameter: 4.0,
            flute_length: 26.0,
            length: 45.0,
            shank_diameter: 4.0,
            flutes: 3,
            corner_radius: 0.0,
            angle_deg: 90.0,
            tip_diameter: 0.0,
            tip_radius: 0.0,
            nominal_rpm: 15000.0,
            nominal_feed: 850.0,
            nominal_plunge_feed: 250.0,
        },
        ToolLibraryEntry {
            number: 3,
            name: "3mm Flat".into(),
            kind: "end_mill".into(),
            diameter: 3.0,
            flute_length: 14.0,
            length: 36.0,
            shank_diameter: 3.0,
            flutes: 3,
            corner_radius: 0.0,
            angle_deg: 90.0,
            tip_diameter: 0.0,
            tip_radius: 0.0,
            nominal_rpm: 16000.0,
            nominal_feed: 750.0,
            nominal_plunge_feed: 220.0,
        },
        ToolLibraryEntry {
            number: 4,
            name: "5.2mm Drill".into(),
            kind: "drill".into(),
            diameter: 5.2,
            flute_length: 45.0,
            length: 65.0,
            shank_diameter: 5.2,
            flutes: 2,
            corner_radius: 0.0,
            angle_deg: 118.0,
            tip_diameter: 0.0,
            tip_radius: 0.0,
            nominal_rpm: 4500.0,
            nominal_feed: 240.0,
            nominal_plunge_feed: 240.0,
        },
        ToolLibraryEntry {
            number: 5,
            name: "6mm 90° Chamfer".into(),
            kind: "chamfer_mill".into(),
            diameter: 6.0,
            flute_length: 12.0,
            length: 38.0,
            shank_diameter: 6.0,
            flutes: 2,
            corner_radius: 0.0,
            angle_deg: 90.0,
            tip_diameter: 0.0,
            tip_radius: 0.0,
            nominal_rpm: 12000.0,
            nominal_feed: 650.0,
            nominal_plunge_feed: 220.0,
        },
        ToolLibraryEntry {
            number: 6,
            name: "6mm Ball Nose".into(),
            kind: "ball_mill".into(),
            diameter: 6.0,
            flute_length: 18.0,
            length: 42.0,
            shank_diameter: 6.0,
            flutes: 2,
            corner_radius: 0.0,
            angle_deg: 90.0,
            tip_diameter: 0.0,
            tip_radius: 0.0,
            nominal_rpm: 14000.0,
            nominal_feed: 900.0,
            nominal_plunge_feed: 280.0,
        },
    ]
}

/// Find a tool in `library` by integer tool number (`tool(1)`) or case-insensitive name (`tool("6mm Flat")`).
pub fn lookup_tool<'a>(
    library: &'a [ToolLibraryEntry],
    key: &rhai::Dynamic,
) -> RhaiResult<&'a ToolLibraryEntry> {
    if let Ok(num) = key.as_int() {
        let n = u32::try_from(num).map_err(|_| cad_err("tool number must be positive"))?;
        return library.iter().find(|t| t.number == n).ok_or_else(|| {
            cad_err(format!(
                "tool T{n} not found in Tool Library (open Tools in the top bar to add it)"
            ))
        });
    }
    if let Ok(name) = key.clone().into_string() {
        let q = name.trim().to_lowercase();
        if let Some(t) = library.iter().find(|t| t.name.trim().to_lowercase() == q) {
            return Ok(t);
        }
        // Allow `"T1"` / `"t1"` shorthand as well
        if let Some(rest) = q.strip_prefix('t')
            && let Ok(n) = rest.parse::<u32>()
            && let Some(t) = library.iter().find(|t| t.number == n)
        {
            return Ok(t);
        }
        return Err(cad_err(format!(
            "tool '{name}' not found in Tool Library (open Tools in the top bar to inspect names)"
        )));
    }
    Err(cad_err(
        "tool(...) expects a tool number (e.g. tool(1)) or name string (e.g. tool(\"6mm Flat\"))",
    ))
}

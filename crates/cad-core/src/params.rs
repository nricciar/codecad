use serde::{Deserialize, Serialize};

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct ScriptParam {
    pub name: String,
    pub value: f64,
    pub min: f64,
    pub max: f64,
    pub step: f64,
    pub is_int: bool,
    pub unit: String,
    pub description: String,
    pub line: usize,
}

/// Parse OpenSCAD-style range annotations on `let` declarations:
///   `let width = 68.0; // [30..120]`
///   `let bore_d = 21.0; // [10..40, 0.5] mm`
///   `let n_bolts = 6; // [3..12, 1]`
pub fn parse_params(script: &str) -> Vec<ScriptParam> {
    let mut out = Vec::new();
    for (idx, line) in script.lines().enumerate() {
        if let Some(p) = parse_param_line(line, idx + 1) {
            out.push(p);
        }
    }
    out
}

fn parse_param_line(line: &str, line_num: usize) -> Option<ScriptParam> {
    let (code_part, comment_part) = line.split_once("//")?;
    let trimmed = code_part.trim();
    let rest = trimmed.strip_prefix("let ")?.trim();
    let (name_raw, val_raw) = rest.split_once('=')?;
    let name = name_raw.trim();
    if name.is_empty() || !name.chars().all(|c| c.is_ascii_alphanumeric() || c == '_') {
        return None;
    }

    let val_str = val_raw.trim().trim_end_matches(';').trim();
    let value: f64 = val_str.parse().ok()?;
    if !value.is_finite() {
        return None;
    }
    let is_int = !val_str.contains('.') && !val_str.contains('e') && !val_str.contains('E');

    // Find `[min..max]` or `[min..max, step]` inside comment
    let c = comment_part.trim();
    let open = c.find('[')?;
    let close = c[open + 1..].find(']')? + open + 1;
    let spec = c[open + 1..close].trim();
    let trailing = c[close + 1..].trim();
    let (unit, description) = split_unit_and_description(trailing);

    let (range_part, step_part) = match spec.split_once(',') {
        Some((r, s)) => (r.trim(), Some(s.trim())),
        None => (spec, None),
    };

    let (min_s, max_s) = range_part.split_once("..")?;
    let min: f64 = min_s.trim().parse().ok()?;
    let max: f64 = max_s.trim().parse().ok()?;
    if !min.is_finite() || !max.is_finite() || max <= min {
        return None;
    }

    let step = if let Some(s) = step_part {
        let parsed: f64 = s.parse().ok()?;
        if parsed > 0.0 && parsed.is_finite() {
            parsed
        } else {
            default_step(min, max, is_int)
        }
    } else {
        default_step(min, max, is_int)
    };

    Some(ScriptParam {
        name: name.to_string(),
        value,
        min,
        max,
        step,
        is_int: is_int && (step - step.round()).abs() < 1e-9,
        unit,
        description,
        line: line_num,
    })
}

/// Separate a short unit (e.g. `mm`, `deg`, `%`) from an optional longer description
/// (e.g. `(1 = flat plate, 3 = standard brick)` or `mm — overall height`).
fn split_unit_and_description(trailing: &str) -> (String, String) {
    if trailing.is_empty() {
        return (String::new(), String::new());
    }
    let mut parts = trailing.splitn(2, char::is_whitespace);
    let first = parts.next().unwrap_or("");
    let rest = parts.next().unwrap_or("").trim();

    let is_short_unit = first.chars().count() <= 4
        && first
            .chars()
            .all(|ch| ch.is_ascii_alphabetic() || matches!(ch, '°' | '%'));

    if is_short_unit {
        let desc = rest
            .trim_start_matches(['-', '—', '–', ':'])
            .trim()
            .trim_start_matches('(')
            .trim_end_matches(')')
            .trim()
            .to_string();
        (first.to_string(), desc)
    } else {
        let desc = trailing
            .trim_start_matches('(')
            .trim_end_matches(')')
            .trim()
            .to_string();
        (String::new(), desc)
    }
}

fn default_step(min: f64, max: f64, is_int: bool) -> f64 {
    if is_int {
        return 1.0;
    }
    let span = max - min;
    if span <= 5.0 {
        0.1
    } else if span <= 30.0 {
        0.5
    } else {
        1.0
    }
}

/// Format a parameter value cleanly while matching integer/float style.
pub fn format_param_value(val: f64, is_int: bool) -> String {
    if is_int {
        format!("{}", val.round() as i64)
    } else {
        let s = format!("{val:.4}");
        let trimmed = s.trim_end_matches('0');
        if trimmed.ends_with('.') {
            format!("{trimmed}0")
        } else {
            trimmed.to_string()
        }
    }
}

/// Surgically update `let <name> = <old>; // [...]` in `script` to `new_val`,
/// preserving all surrounding formatting and comments.
pub fn update_param_in_script(
    script: &str,
    target_name: &str,
    new_val: f64,
    is_int: bool,
) -> String {
    let mut lines: Vec<String> = script.split('\n').map(String::from).collect();
    for (idx, line) in lines.iter_mut().enumerate() {
        if let Some(p) = parse_param_line(line, idx + 1)
            && p.name == target_name
        {
            if let Some(eq_idx) = line.find('=')
                && let Some(comment_idx) = line.find("//")
                && eq_idx < comment_idx
            {
                let before_val = &line[..=eq_idx];
                let after_eq = &line[eq_idx + 1..comment_idx];
                let trailing_comment = &line[comment_idx..];

                // Preserve leading spaces after `=` and trailing spaces before `//`
                let lead_ws_len = after_eq.len() - after_eq.trim_start().len();
                let lead_ws = &after_eq[..lead_ws_len];
                let has_semi = after_eq.contains(';');
                let trail_ws_len = after_eq.len() - after_eq.trim_end().len();
                let trail_ws = &after_eq[after_eq.len() - trail_ws_len..];

                let formatted = format_param_value(new_val, is_int);
                let semi = if has_semi { ";" } else { "" };
                *line =
                    format!("{before_val}{lead_ws}{formatted}{semi}{trail_ws}{trailing_comment}");
            }
            break;
        }
    }
    lines.join("\n")
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn parses_and_updates_params_cleanly() {
        let src = "\
let width  = 68.0; // [30..120, 2] mm
let holes  = 6;    // [3..12, 1]
let plates = 3;    // [1..6, 1] (1 = flat plate, 3 = standard brick)
let plain  = 10.0; // normal comment
";
        let params = parse_params(src);
        assert_eq!(params.len(), 3);
        assert_eq!(params[0].name, "width");
        assert_eq!(params[0].value, 68.0);
        assert_eq!(params[0].min, 30.0);
        assert_eq!(params[0].max, 120.0);
        assert_eq!(params[0].step, 2.0);
        assert_eq!(params[0].unit, "mm");
        assert_eq!(params[0].description, "");
        assert!(!params[0].is_int);

        assert_eq!(params[1].name, "holes");
        assert!(params[1].is_int);

        assert_eq!(params[2].name, "plates");
        assert_eq!(params[2].unit, "");
        assert_eq!(params[2].description, "1 = flat plate, 3 = standard brick");

        let updated = update_param_in_script(src, "width", 84.5, false);
        assert!(updated.contains("let width  = 84.5; // [30..120, 2] mm"));
        let updated2 = update_param_in_script(&updated, "holes", 8.0, true);
        assert!(updated2.contains("let holes  = 8;    // [3..12, 1]"));
    }
}

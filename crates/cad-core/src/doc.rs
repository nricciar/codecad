/// Parse a script's display name from a header comment at the top of the file:
///   `// @name: My Custom Bracket`
///   `// @name My Custom Bracket`
///
/// Only scans leading blank/comment lines before the first code line.
/// Returns `None` if no `@name` comment is present or if the name is empty.
pub fn parse_script_name(script: &str) -> Option<String> {
    for line in script.lines() {
        let trimmed = line.trim();
        if trimmed.is_empty() {
            continue;
        }
        if let Some(comment) = trimmed.strip_prefix("//") {
            let c = comment.trim();
            if let Some(rest) = c
                .strip_prefix("@name:")
                .or_else(|| c.strip_prefix("@name "))
                .or_else(|| c.strip_prefix("@name\t"))
            {
                let name = rest.trim();
                if !name.is_empty() {
                    return Some(name.to_string());
                }
                return None;
            }
            continue;
        }
        // Stop scanning once real code starts
        break;
    }
    None
}

/// Insert, update, or remove the `// @name: ...` header comment at the top of `script`.
/// Passing an empty/whitespace name removes any existing `@name` comment (reverting to Untitled).
pub fn set_script_name(script: &str, new_name: &str) -> String {
    let clean_name = new_name.trim();
    let mut lines: Vec<String> = if script.is_empty() {
        Vec::new()
    } else {
        script.split('\n').map(String::from).collect()
    };

    // Look for an existing `@name` comment in the header comment block
    let mut existing_idx: Option<usize> = None;
    for (idx, line) in lines.iter().enumerate() {
        let trimmed = line.trim();
        if trimmed.is_empty() {
            continue;
        }
        if let Some(comment) = trimmed.strip_prefix("//") {
            let c = comment.trim();
            if c == "@name"
                || c.starts_with("@name:")
                || c.starts_with("@name ")
                || c.starts_with("@name\t")
            {
                existing_idx = Some(idx);
                break;
            }
            continue;
        }
        break;
    }

    if clean_name.is_empty() {
        if let Some(idx) = existing_idx {
            lines.remove(idx);
        }
    } else {
        let header = format!("// @name: {clean_name}");
        if let Some(idx) = existing_idx {
            lines[idx] = header;
        } else {
            lines.insert(0, header);
        }
    }

    lines.join("\n")
}

/// Turn an optional display name into a clean lowercase filename stem (without extension).
pub fn sanitize_filename_stem(name: Option<&str>) -> String {
    let raw = name
        .map(str::trim)
        .filter(|s| !s.is_empty())
        .unwrap_or("untitled");
    let mut out = String::with_capacity(raw.len());
    let mut prev_underscore = false;
    for ch in raw.chars() {
        if ch.is_ascii_alphanumeric() {
            out.push(ch.to_ascii_lowercase());
            prev_underscore = false;
        } else if !prev_underscore && !out.is_empty() {
            out.push('_');
            prev_underscore = true;
        }
    }
    let trimmed = out.trim_end_matches('_');
    if trimmed.is_empty() {
        "untitled".into()
    } else {
        trimmed.to_string()
    }
}

/// Disambiguate a list of display names (newest-first order) so duplicates get
/// ` (2)`, ` (3)`, etc., keeping the oldest copy unnumbered.
pub fn disambiguate_names(raw_names: &[String]) -> Vec<String> {
    use std::collections::HashMap;

    let mut counts: HashMap<String, usize> = HashMap::new();
    let mut out = vec![String::new(); raw_names.len()];

    // Walk oldest -> newest (reverse of newest-first list) so the original keeps the clean name
    for (idx, name) in raw_names.iter().enumerate().rev() {
        let key = name.to_lowercase();
        let n = counts.entry(key).or_insert(0);
        *n += 1;
        out[idx] = if *n == 1 {
            name.clone()
        } else {
            format!("{name} ({n})")
        };
    }
    out
}

/// Given a desired `base_name` and existing display names, pick the first unused
/// `base_name (2)`, `base_name (3)`, ... (case-insensitive).
pub fn next_unique_name(base_name: &str, existing: &[String]) -> String {
    let base = base_name.trim();
    let has = |candidate: &str| {
        existing
            .iter()
            .any(|e| e.trim().eq_ignore_ascii_case(candidate))
    };
    if !has(base) {
        return base.to_string();
    }
    let mut n = 2usize;
    loop {
        let candidate = format!("{base} ({n})");
        if !has(&candidate) {
            return candidate;
        }
        n += 1;
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn parses_sets_and_clears_script_name() {
        assert_eq!(parse_script_name("let x = 1;"), None);
        assert_eq!(
            parse_script_name("// @name: Servo Mount\nlet x = 1;"),
            Some("Servo Mount".into())
        );
        assert_eq!(
            parse_script_name("\n// intro\n// @name Gear Hub\nlet x = 1;"),
            Some("Gear Hub".into())
        );
        // Ignores @name after code begins
        assert_eq!(parse_script_name("let x = 1;\n// @name: Late"), None);

        let added = set_script_name("let x = 1;", "My Part");
        assert_eq!(added, "// @name: My Part\nlet x = 1;");

        let renamed = set_script_name(&added, "Renamed Part");
        assert_eq!(renamed, "// @name: Renamed Part\nlet x = 1;");

        let cleared = set_script_name(&renamed, "   ");
        assert_eq!(cleared, "let x = 1;");
        assert_eq!(parse_script_name(&cleared), None);
    }

    #[test]
    fn sanitizes_filename_stems() {
        assert_eq!(sanitize_filename_stem(None), "untitled");
        assert_eq!(
            sanitize_filename_stem(Some("My Cool Bracket #2!")),
            "my_cool_bracket_2"
        );
        assert_eq!(sanitize_filename_stem(Some("   ")), "untitled");
    }

    #[test]
    fn disambiguates_duplicate_names_oldest_first() {
        // Newest-first order: newest Untitled gets (3), oldest stays Untitled
        let raw = vec![
            "Untitled".into(),
            "Bracket".into(),
            "Untitled".into(),
            "Untitled".into(),
        ];
        assert_eq!(
            disambiguate_names(&raw),
            vec!["Untitled (3)", "Bracket", "Untitled (2)", "Untitled"]
        );

        let existing = vec!["Bracket".into(), "Bracket (2)".into()];
        assert_eq!(next_unique_name("Bracket", &existing), "Bracket (3)");
        assert_eq!(next_unique_name("Gear", &existing), "Gear");
    }
}

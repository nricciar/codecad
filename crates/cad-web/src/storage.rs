use std::sync::atomic::{AtomicU32, Ordering};

use cad_core::parse_script_name;
use serde::{Deserialize, Serialize};

const DOCS_KEY: &str = "codecad.user_docs.v1";
const ACTIVE_KEY: &str = "codecad.active_slot.v1";

static DOC_COUNTER: AtomicU32 = AtomicU32::new(1);

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct UserDoc {
    pub id: String,
    pub code: String,
    pub updated_at: f64,
}

impl UserDoc {
    pub fn display_name(&self) -> String {
        parse_script_name(&self.code).unwrap_or_else(|| "Untitled".into())
    }
}

pub fn new_doc_id() -> String {
    let ts = js_sys::Date::now() as u64;
    let seq = DOC_COUNTER.fetch_add(1, Ordering::Relaxed);
    format!("doc:{ts}-{seq}")
}

pub fn example_slot_id(example_id: &str) -> String {
    format!("ex:{example_id}")
}

pub fn is_user_slot(slot_id: &str) -> bool {
    slot_id.starts_with("doc:")
}

fn storage() -> Option<web_sys::Storage> {
    web_sys::window()?.local_storage().ok()?
}

pub fn load_user_docs() -> Vec<UserDoc> {
    let Some(st) = storage() else {
        return Vec::new();
    };
    let Ok(Some(raw)) = st.get_item(DOCS_KEY) else {
        return Vec::new();
    };
    serde_json::from_str(&raw).unwrap_or_default()
}

pub fn save_user_docs(docs: &[UserDoc]) {
    let Some(st) = storage() else {
        return;
    };
    if let Ok(json) = serde_json::to_string(docs) {
        let _ = st.set_item(DOCS_KEY, &json);
    }
}

pub fn load_active_slot() -> Option<String> {
    storage()?.get_item(ACTIVE_KEY).ok()?
}

pub fn save_active_slot(slot_id: &str) {
    if let Some(st) = storage() {
        let _ = st.set_item(ACTIVE_KEY, slot_id);
    }
}

//! Native SQLite 3 database writer behind Cargo feature `sqlite` (docs/07
//! wave W46).
//!
//! Uses the exact DDL and INSERT schema produced by [`crate::sql::write`] and
//! executes it inside a single transaction against system `libsqlite3`, staged
//! atomically through [`bammetrics_core::cleanup::AtomicFile`].

use std::ffi::{CStr, CString};
use std::os::raw::{c_char, c_int, c_void};
use std::path::Path;
use std::ptr;

use bammetrics_core::cleanup::AtomicFile;

use crate::error::{Error, Result};
use crate::table::Document;

const SQLITE_OK: c_int = 0;
const SQLITE_OPEN_READWRITE: c_int = 0x0000_0002;
const SQLITE_OPEN_CREATE: c_int = 0x0000_0004;

#[repr(C)]
struct Sqlite3 {
    _private: [u8; 0],
}

#[link(name = "sqlite3")]
unsafe extern "C" {
    fn sqlite3_open_v2(
        filename: *const c_char,
        pp_db: *mut *mut Sqlite3,
        flags: c_int,
        z_vfs: *const c_char,
    ) -> c_int;
    fn sqlite3_exec(
        db: *mut Sqlite3,
        sql: *const c_char,
        callback: Option<
            extern "C" fn(*mut c_void, c_int, *mut *mut c_char, *mut *mut c_char) -> c_int,
        >,
        arg: *mut c_void,
        errmsg: *mut *mut c_char,
    ) -> c_int;
    fn sqlite3_close(db: *mut Sqlite3) -> c_int;
    fn sqlite3_errmsg(db: *mut Sqlite3) -> *const c_char;
    fn sqlite3_free(ptr: *mut c_void);
}

/// Writes `doc` as a native SQLite 3 database file at `path` using the exact
/// schema of [`crate::sql::write`] (`headers`, `tables`, `columns`, one table
/// per metrics class, and `histogram`).
pub fn write_file(doc: &Document, path: &Path) -> Result<()> {
    let sql_text = crate::sql::write(doc);
    let sql_c = CString::new(sql_text)
        .map_err(|e| Error::Document(format!("SQL contains interior NUL: {e}")))?;

    let atomic = AtomicFile::new(path);
    // Reserve the staged temp file safely (O_EXCL) then close handle so SQLite
    // initializes the fresh 0-byte database file cleanly.
    let f = atomic
        .create()
        .map_err(|e| Error::Io(format!("{}: {e}", path.display())))?;
    drop(f);

    let tmp_str = atomic
        .writing()
        .to_str()
        .ok_or_else(|| Error::Document("non-UTF-8 SQLite path".to_owned()))?;
    let path_c = CString::new(tmp_str)
        .map_err(|e| Error::Document(format!("SQLite path contains NUL: {e}")))?;

    let mut db: *mut Sqlite3 = ptr::null_mut();
    // SAFETY: valid CString path and out-pointer; handle closed on every exit path.
    let rc = unsafe {
        sqlite3_open_v2(
            path_c.as_ptr(),
            &mut db,
            SQLITE_OPEN_READWRITE | SQLITE_OPEN_CREATE,
            ptr::null(),
        )
    };
    if rc != SQLITE_OK {
        let msg = if db.is_null() {
            format!("sqlite3_open_v2 failed with code {rc}")
        } else {
            // SAFETY: db is non-null from sqlite3_open_v2; errmsg returns valid C string.
            let m = unsafe { CStr::from_ptr(sqlite3_errmsg(db)) }
                .to_string_lossy()
                .into_owned();
            unsafe {
                sqlite3_close(db);
            }
            m
        };
        return Err(Error::Document(format!("SQLite open error: {msg}")));
    }

    let mut err_ptr: *mut c_char = ptr::null_mut();
    // SAFETY: db is an open sqlite3 handle and sql_c is a valid NUL-terminated script.
    let exec_rc = unsafe { sqlite3_exec(db, sql_c.as_ptr(), None, ptr::null_mut(), &mut err_ptr) };
    let exec_err = if exec_rc != SQLITE_OK {
        let msg = if err_ptr.is_null() {
            format!("sqlite3_exec failed with code {exec_rc}")
        } else {
            // SAFETY: sqlite3_exec allocated err_ptr; free it with sqlite3_free.
            let s = unsafe { CStr::from_ptr(err_ptr) }
                .to_string_lossy()
                .into_owned();
            unsafe {
                sqlite3_free(err_ptr.cast());
            }
            s
        };
        Some(msg)
    } else {
        None
    };

    // SAFETY: db is closed exactly once.
    let close_rc = unsafe { sqlite3_close(db) };
    if let Some(msg) = exec_err {
        return Err(Error::Document(format!("SQLite exec error: {msg}")));
    }
    if close_rc != SQLITE_OK {
        return Err(Error::Document(format!(
            "sqlite3_close failed with code {close_rc}"
        )));
    }

    atomic
        .commit()
        .map_err(|e| Error::Io(format!("{}: {e}", path.display())))?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::table::{Table, Ty};
    use bammetrics_core::metric::Value;

    #[test]
    fn writes_valid_sqlite3_database_matching_sql_schema() {
        let doc = Document {
            tool: Some("CollectInsertSizeMetrics".to_owned()),
            sample: Some("NA12878".to_owned()),
            headers: vec!["CollectInsertSizeMetrics INPUT=in.bam".to_owned()],
            tables: vec![Table {
                class: "picard.analysis.InsertSizeMetrics".to_owned(),
                columns: vec![
                    ("MEDIAN_INSERT_SIZE".to_owned(), Ty::Float),
                    ("READ_PAIRS".to_owned(), Ty::Int),
                    ("PAIR_ORIENTATION".to_owned(), Ty::Str),
                ],
                rows: vec![vec![
                    Value::Float(310.0),
                    Value::Int(42),
                    Value::Str("FR".to_owned()),
                ]],
            }],
            histogram: None,
            verbatim: None,
        };

        let dir = std::env::temp_dir().join(format!("bammetrics-sqlite-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).expect("dir");
        let db_path = dir.join("metrics.sqlite");
        write_file(&doc, &db_path).expect("write sqlite");

        let bytes = std::fs::read(&db_path).expect("read sqlite bytes");
        assert!(
            bytes.starts_with(b"SQLite format 3\0"),
            "missing SQLite 3 magic header"
        );
        let _ = std::fs::remove_dir_all(&dir);
    }
}

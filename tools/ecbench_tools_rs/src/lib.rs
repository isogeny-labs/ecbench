//! Zero-dependency (`std`-only) native Rust implementation of `ecbench`'s
//! developer and CI tools (`crypto-inputs` and `goal-brief`).

use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet, VecDeque};
use std::fmt::Write as _;
use std::fs;
use std::io::{self, BufRead, BufReader, BufWriter, Read, Write};
use std::path::{Path, PathBuf};
use std::process::{Child, ChildStdin, ChildStdout, Command, Stdio};

pub mod crypto_inputs {
    use super::*;

    const BATCH_CHUNK: usize = 256;

    #[inline]
    fn is_word_char(c: char) -> bool {
        c.is_alphanumeric() || c == '_'
    }

    #[inline]
    fn skip_ws(s: &str, mut idx: usize) -> usize {
        let bytes = s.as_bytes();
        while idx < bytes.len() {
            let b = bytes[idx];
            if b < 0x80 {
                if matches!(b, b' ' | b'\t' | b'\n' | b'\r' | 0x0b | 0x0c) {
                    idx += 1;
                } else {
                    break;
                }
            } else if let Some(c) = s[idx..].chars().next() {
                if c.is_whitespace() {
                    idx += c.len_utf8();
                } else {
                    break;
                }
            } else {
                break;
            }
        }
        idx
    }

    #[inline]
    fn parse_quoted_no_nl(s: &str, idx: usize) -> Option<(&str, usize)> {
        let bytes = s.as_bytes();
        if bytes.get(idx) != Some(&b'"') {
            return None;
        }
        let start = idx + 1;
        let mut end = start;
        while end < bytes.len() {
            match bytes[end] {
                b'"' => {
                    if end > start {
                        return Some((&s[start..end], end + 1));
                    } else {
                        return None;
                    }
                }
                b'\n' => return None,
                _ => end += 1,
            }
        }
        None
    }

    #[inline]
    fn prev_is_word(s: &str, idx: usize) -> bool {
        if idx == 0 {
            return false;
        }
        let b = s.as_bytes()[idx - 1];
        if b < 0x80 {
            b.is_ascii_alphanumeric() || b == b'_'
        } else {
            s[..idx].chars().next_back().is_some_and(is_word_char)
        }
    }

    /// Match `r'=\s*\{[^}\n]*\bpath\s*=\s*"([^"\n]+)"'`.
    pub fn find_path_deps(text: &str) -> Vec<&str> {
        let mut out = Vec::new();
        if !text.contains("path") {
            return out;
        }
        let bytes = text.as_bytes();
        let mut i = 0;
        while let Some(rel_eq) = text[i..].find('=') {
            let eq_idx = i + rel_eq;
            let brace_idx = skip_ws(text, eq_idx + 1);
            if bytes.get(brace_idx) != Some(&b'{') {
                i = eq_idx + 1;
                continue;
            }
            let mut span_end = brace_idx + 1;
            while span_end < bytes.len() && bytes[span_end] != b'}' && bytes[span_end] != b'\n' {
                span_end += 1;
            }
            // Collect candidate `path` positions inside `brace_idx + 1 .. span_end`
            // and check right-to-left to match greedy `[^}\n]*`.
            let mut candidates = Vec::new();
            let mut search_pos = brace_idx + 1;
            while search_pos + 4 <= span_end {
                if let Some(rel_p) = text[search_pos..span_end].find("path") {
                    let p = search_pos + rel_p;
                    candidates.push(p);
                    search_pos = p + 4;
                } else {
                    break;
                }
            }
            let mut matched = None;
            for &p in candidates.iter().rev() {
                if prev_is_word(text, p) {
                    continue;
                }
                let j1 = skip_ws(text, p + 4);
                if bytes.get(j1) != Some(&b'=') {
                    continue;
                }
                let j2 = skip_ws(text, j1 + 1);
                if let Some((val, next_i)) = parse_quoted_no_nl(text, j2) {
                    matched = Some((val, next_i));
                    break;
                }
            }
            if let Some((val, next_i)) = matched {
                out.push(val);
                i = next_i;
            } else {
                i = eq_idx + 1;
            }
        }
        out
    }

    /// Match `r'#\[\s*path\s*=\s*"([^"\n]+)"\s*\]'`.
    pub fn find_path_sources(text: &str) -> Vec<&str> {
        let mut out = Vec::new();
        let bytes = text.as_bytes();
        let mut i = 0;
        while let Some(rel) = text[i..].find("#[") {
            let start = i + rel;
            let j1 = skip_ws(text, start + 2);
            if !text[j1..].starts_with("path") {
                i = start + 2;
                continue;
            }
            let j2 = skip_ws(text, j1 + 4);
            if bytes.get(j2) != Some(&b'=') {
                i = start + 2;
                continue;
            }
            let j3 = skip_ws(text, j2 + 1);
            let Some((val, j4)) = parse_quoted_no_nl(text, j3) else {
                i = start + 2;
                continue;
            };
            let j5 = skip_ws(text, j4);
            if bytes.get(j5) != Some(&b']') {
                i = start + 2;
                continue;
            }
            out.push(val);
            i = j5 + 1;
        }
        out
    }

    /// Match `r'\binclude!\(\s*"([^"\n]+)"\s*\)'`.
    pub fn find_include_sources(text: &str) -> Vec<&str> {
        const LIT: &str = "include!(";
        let mut out = Vec::new();
        let bytes = text.as_bytes();
        let mut i = 0;
        while let Some(rel) = text[i..].find(LIT) {
            let start = i + rel;
            if prev_is_word(text, start) {
                i = start + LIT.len();
                continue;
            }
            let j1 = skip_ws(text, start + LIT.len());
            let Some((val, j2)) = parse_quoted_no_nl(text, j1) else {
                i = start + LIT.len();
                continue;
            };
            let j3 = skip_ws(text, j2);
            if bytes.get(j3) != Some(&b')') {
                i = start + LIT.len();
                continue;
            }
            out.push(val);
            i = j3 + 1;
        }
        out
    }

    /// Match `r'include_(?:str|bytes)!\(\s*"([^"\n]+)"'`.
    pub fn find_embeds(text: &str) -> Vec<&str> {
        let mut out = Vec::new();
        let mut i = 0;
        while let Some(rel) = text[i..].find("include_") {
            let start = i + rel;
            let rest = &text[start + 8..];
            let after_macro = if rest.starts_with("str!(") {
                start + 13
            } else if rest.starts_with("bytes!(") {
                start + 15
            } else {
                i = start + 8;
                continue;
            };
            let j1 = skip_ws(text, after_macro);
            if let Some((val, j2)) = parse_quoted_no_nl(text, j1) {
                out.push(val);
                i = j2;
            } else {
                i = after_macro;
            }
        }
        out
    }

    /// Match `r'include_(?:str|bytes)!\(\s*concat!\(\s*env!\("CARGO_MANIFEST_DIR"\),\s*"([^"\n]+)"'`.
    pub fn find_embed_roots(text: &str) -> Vec<&str> {
        const ENV_LIT: &str = "env!(\"CARGO_MANIFEST_DIR\"),";
        let mut out = Vec::new();
        let mut i = 0;
        while let Some(rel) = text[i..].find("include_") {
            let start = i + rel;
            let rest = &text[start + 8..];
            let after_macro = if rest.starts_with("str!(") {
                start + 13
            } else if rest.starts_with("bytes!(") {
                start + 15
            } else {
                i = start + 8;
                continue;
            };
            let j1 = skip_ws(text, after_macro);
            if !text[j1..].starts_with("concat!(") {
                i = after_macro;
                continue;
            }
            let j2 = skip_ws(text, j1 + 8);
            if !text[j2..].starts_with(ENV_LIT) {
                i = after_macro;
                continue;
            }
            let j3 = skip_ws(text, j2 + ENV_LIT.len());
            if let Some((val, j4)) = parse_quoted_no_nl(text, j3) {
                out.push(val);
                i = j4;
            } else {
                i = after_macro;
            }
        }
        out
    }

    pub fn norm(path: &str) -> Result<String, String> {
        let mut parts: Vec<&str> = Vec::new();
        for part in path.split('/') {
            if part.is_empty() || part == "." {
                continue;
            }
            if part == ".." {
                if parts.is_empty() {
                    return Err(format!("path escapes the crypto checkout: {path}"));
                }
                parts.pop();
            } else {
                parts.push(part);
            }
        }
        Ok(parts.join("/"))
    }

    #[inline]
    pub fn parent_dir(path: &str) -> &str {
        match path.rfind('/') {
            Some(idx) => &path[..idx],
            None => ".",
        }
    }

    pub fn owner_crate<'a>(path: &str, crates_set: &HashSet<&'a str>) -> &'a str {
        let mut end = path.len();
        while let Some(idx) = path[..end].rfind('/') {
            if idx == 0 {
                break;
            }
            if let Some(&hit) = crates_set.get(&path[..idx]) {
                return hit;
            }
            end = idx;
        }
        ""
    }

    #[inline]
    fn fx_hash(mut bytes: &[u8]) -> u64 {
        const K: u64 = 0x517c_c1b7_2722_0a95;
        let mut h: u64 = 0xcbf2_9ce4_8422_2325;
        while bytes.len() >= 8 {
            let word = u64::from_le_bytes([
                bytes[0], bytes[1], bytes[2], bytes[3], bytes[4], bytes[5], bytes[6], bytes[7],
            ]);
            h = (h.rotate_left(5) ^ word).wrapping_mul(K);
            bytes = &bytes[8..];
        }
        for &b in bytes {
            h = (h.rotate_left(5) ^ (b as u64)).wrapping_mul(K);
        }
        h ^ (h >> 32)
    }

    /// Zero-copy open-addressed hash set over borrowed byte slices from `ls-tree`.
    struct TrackedSet<'a> {
        slots: Vec<Option<&'a [u8]>>,
        mask: usize,
        len: usize,
    }

    impl<'a> TrackedSet<'a> {
        fn with_estimated_bytes(buf_len: usize) -> Self {
            let est_items = (buf_len / 48).max(16);
            let cap = (est_items * 2).next_power_of_two().max(64);
            Self {
                slots: vec![None; cap],
                mask: cap - 1,
                len: 0,
            }
        }

        #[inline]
        fn insert(&mut self, item: &'a [u8]) {
            if (self.len + 1) * 10 >= self.slots.len() * 7 {
                self.grow();
            }
            let mut idx = (fx_hash(item) as usize) & self.mask;
            loop {
                match self.slots[idx] {
                    None => {
                        self.slots[idx] = Some(item);
                        self.len += 1;
                        return;
                    }
                    Some(existing) if existing == item => return,
                    Some(_) => idx = (idx + 1) & self.mask,
                }
            }
        }

        #[inline]
        fn contains(&self, item: &[u8]) -> bool {
            let mut idx = (fx_hash(item) as usize) & self.mask;
            loop {
                match self.slots[idx] {
                    None => return false,
                    Some(existing) if existing == item => return true,
                    Some(_) => idx = (idx + 1) & self.mask,
                }
            }
        }

        fn grow(&mut self) {
            let new_cap = self.slots.len() * 2;
            let new_mask = new_cap - 1;
            let mut new_slots = vec![None; new_cap];
            for item in self.slots.drain(..).flatten() {
                let mut idx = (fx_hash(item) as usize) & new_mask;
                while new_slots[idx].is_some() {
                    idx = (idx + 1) & new_mask;
                }
                new_slots[idx] = Some(item);
            }
            self.slots = new_slots;
            self.mask = new_mask;
        }
    }

    #[inline]
    fn top_prefix(path: &[u8]) -> &[u8] {
        match path.iter().position(|&b| b == b'/') {
            Some(idx) => &path[..idx],
            None => b"",
        }
    }

    /// Lazily indexes `ls-tree` byte ranges per top-level directory so huge
    /// unreferenced subtrees (e.g. 500k `.artifacts/` blobs) are never hashed.
    struct LazyTrackedIndex<'a> {
        buf: &'a [u8],
        spans: HashMap<&'a [u8], Vec<(usize, usize)>>,
        built: HashMap<&'a [u8], TrackedSet<'a>>,
    }

    impl<'a> LazyTrackedIndex<'a> {
        fn build_and_collect_rs(buf: &'a [u8], crate_roots: &[String]) -> (Self, Vec<&'a str>) {
            let mut spans: HashMap<&'a [u8], Vec<(usize, usize)>> = HashMap::with_capacity(64);
            let mut rs_files: Vec<&'a str> = Vec::new();

            let mut cur_key: Option<&'a [u8]> = None;
            let mut span_start: usize = 0;
            let mut pos: usize = 0;

            while pos < buf.len() {
                let rel_nl = buf[pos..].iter().position(|&b| b == b'\n');
                let line_end = match rel_nl {
                    Some(off) => pos + off,
                    None => buf.len(),
                };
                let next_pos = (line_end + 1).min(buf.len());
                let line = &buf[pos..line_end];
                if !line.is_empty() {
                    let key = top_prefix(line);
                    match cur_key {
                        Some(k) if k == key => {}
                        Some(prev_k) => {
                            spans.entry(prev_k).or_default().push((span_start, pos));
                            cur_key = Some(key);
                            span_start = pos;
                        }
                        None => {
                            cur_key = Some(key);
                            span_start = pos;
                        }
                    }
                    if line.len() >= 4 && &line[line.len() - 3..] == b".rs" {
                        if let Ok(path_str) = std::str::from_utf8(line) {
                            if crate_roots.iter().any(|r| path_str.starts_with(r.as_str())) {
                                rs_files.push(path_str);
                            }
                        }
                    }
                }
                if rel_nl.is_none() {
                    break;
                }
                pos = next_pos;
            }
            if let Some(prev_k) = cur_key {
                spans
                    .entry(prev_k)
                    .or_default()
                    .push((span_start, buf.len()));
            }
            rs_files.sort_unstable();
            (
                Self {
                    buf,
                    spans,
                    built: HashMap::with_capacity(16),
                },
                rs_files,
            )
        }

        fn contains(&mut self, item: &[u8]) -> bool {
            let key = top_prefix(item);
            if let Some(set) = self.built.get(key) {
                return set.contains(item);
            }
            let Some((owned_key, ranges)) = self.spans.remove_entry(key) else {
                return false;
            };
            let total_bytes: usize = ranges.iter().map(|(s, e)| e - s).sum();
            let mut set = TrackedSet::with_estimated_bytes(total_bytes);
            for (s, e) in ranges {
                for line in self.buf[s..e].split(|&b| b == b'\n') {
                    if !line.is_empty() {
                        set.insert(line);
                    }
                }
            }
            let hit = set.contains(item);
            self.built.insert(owned_key, set);
            hit
        }
    }

    struct BatchGitReader {
        child: Child,
        stdin: Option<BufWriter<ChildStdin>>,
        stdout: BufReader<ChildStdout>,
        header_buf: Vec<u8>,
        blob_buf: Vec<u8>,
    }

    impl BatchGitReader {
        fn spawn(repo: &str) -> Result<Self, String> {
            let mut child = Command::new("git")
                .args(["-C", repo, "cat-file", "--batch"])
                .stdin(Stdio::piped())
                .stdout(Stdio::piped())
                .stderr(Stdio::inherit())
                .spawn()
                .map_err(|e| format!("failed to spawn git cat-file --batch: {e}"))?;
            let stdin = child.stdin.take().ok_or("missing cat-file stdin")?;
            let stdout = child.stdout.take().ok_or("missing cat-file stdout")?;
            Ok(Self {
                child,
                stdin: Some(BufWriter::with_capacity(64 * 1024, stdin)),
                stdout: BufReader::with_capacity(128 * 1024, stdout),
                header_buf: Vec::with_capacity(256),
                blob_buf: Vec::with_capacity(64 * 1024),
            })
        }

        fn queue_path(&mut self, path: &str) -> Result<(), String> {
            let stdin = self.stdin.as_mut().ok_or("cat-file stdin closed")?;
            stdin
                .write_all(b"HEAD:")
                .and_then(|_| stdin.write_all(path.as_bytes()))
                .and_then(|_| stdin.write_all(b"\n"))
                .map_err(|e| format!("failed writing to git cat-file: {e}"))
        }

        fn flush_requests(&mut self) -> Result<(), String> {
            let stdin = self.stdin.as_mut().ok_or("cat-file stdin closed")?;
            stdin
                .flush()
                .map_err(|e| format!("failed flushing git cat-file: {e}"))
        }

        fn read_next_blob(&mut self) -> Result<Option<&[u8]>, String> {
            self.header_buf.clear();
            let n = self
                .stdout
                .read_until(b'\n', &mut self.header_buf)
                .map_err(|e| format!("failed reading git cat-file header: {e}"))?;
            if n == 0 {
                return Ok(None);
            }
            if self.header_buf.last() == Some(&b'\n') {
                self.header_buf.pop();
            }
            if self.header_buf.last() == Some(&b'\r') {
                self.header_buf.pop();
            }
            if self.header_buf.is_empty() || self.header_buf.ends_with(b" missing") {
                return Ok(None);
            }
            // Format: `<oid> <type> <size>`
            let Some(sp2) = self.header_buf.iter().rposition(|&b| b == b' ') else {
                return Ok(None);
            };
            let Some(sp1) = self.header_buf[..sp2].iter().rposition(|&b| b == b' ') else {
                return Ok(None);
            };
            let _ = sp1;
            let size_str = std::str::from_utf8(&self.header_buf[sp2 + 1..])
                .map_err(|_| "invalid size in cat-file header".to_string())?;
            let size: usize = size_str
                .parse()
                .map_err(|_| format!("invalid integer size in cat-file header: {size_str}"))?;
            self.blob_buf.resize(size, 0);
            self.stdout
                .read_exact(&mut self.blob_buf[..size])
                .map_err(|e| format!("failed reading blob payload: {e}"))?;
            let mut lf = [0u8; 1];
            self.stdout
                .read_exact(&mut lf)
                .map_err(|e| format!("failed reading trailing LF from cat-file: {e}"))?;
            Ok(Some(&self.blob_buf[..size]))
        }
    }

    impl Drop for BatchGitReader {
        fn drop(&mut self) {
            self.stdin.take();
            let _ = self.child.wait();
        }
    }

    pub fn collect_patterns(repo: &str) -> Result<Vec<String>, String> {
        let mut ls_child = Command::new("git")
            .args(["-C", repo, "ls-tree", "-r", "--name-only", "HEAD"])
            .stdout(Stdio::piped())
            .stderr(Stdio::piped())
            .spawn()
            .map_err(|e| format!("failed to spawn git ls-tree: {e}"))?;
        let mut ls_stdout = ls_child.stdout.take().ok_or("missing ls-tree stdout")?;
        let mut ls_stderr = ls_child.stderr.take().ok_or("missing ls-tree stderr")?;

        let mut reader = BatchGitReader::spawn(repo)?;

        // Run `git ls-tree` output ingestion concurrently with `Cargo.toml` manifest BFS.
        let (ls_res, crates_res) = std::thread::scope(|s| {
            let ls_handle = s.spawn(move || -> Result<Vec<u8>, String> {
                let mut buf = Vec::with_capacity(64 * 1024);
                ls_stdout
                    .read_to_end(&mut buf)
                    .map_err(|e| format!("failed reading git ls-tree stdout: {e}"))?;
                let mut err_buf = Vec::new();
                let _ = ls_stderr.read_to_end(&mut err_buf);
                let status = ls_child
                    .wait()
                    .map_err(|e| format!("failed waiting on git ls-tree: {e}"))?;
                if !status.success() {
                    let msg = String::from_utf8_lossy(&err_buf).trim().to_string();
                    return Err(if msg.is_empty() {
                        format!("git ls-tree exited with {status}")
                    } else {
                        msg
                    });
                }
                Ok(buf)
            });

            let crates_res = (|| -> Result<Vec<String>, String> {
                let mut crates: Vec<String> = Vec::new();
                let mut crates_seen: HashSet<String> = HashSet::new();
                let mut wave: Vec<String> = vec![".".to_string()];

                while !wave.is_empty() {
                    let mut next_wave: Vec<String> = Vec::new();
                    for chunk in wave.chunks(BATCH_CHUNK) {
                        for crate_dir in chunk {
                            if crate_dir == "." {
                                reader.queue_path("Cargo.toml")?;
                            } else {
                                reader.queue_path(&format!("{crate_dir}/Cargo.toml"))?;
                            }
                        }
                        reader.flush_requests()?;
                        for crate_dir in chunk {
                            let Some(raw) = reader.read_next_blob()? else {
                                continue;
                            };
                            let text = String::from_utf8_lossy(raw);
                            for rel in find_path_deps(&text) {
                                let dep = norm(&format!("{crate_dir}/{rel}"))?;
                                if crates_seen.insert(dep.clone()) {
                                    crates.push(dep.clone());
                                    next_wave.push(dep);
                                }
                            }
                        }
                    }
                    wave = next_wave;
                }
                Ok(crates)
            })();

            let ls_res = ls_handle
                .join()
                .unwrap_or_else(|_| Err("git ls-tree reader thread panicked".to_string()));
            (ls_res, crates_res)
        });

        let ls_buf = ls_res?;
        let crates = crates_res?;

        let mut patterns = Vec::with_capacity(crates.len() * 4 + 64);
        let mut crates_set: HashSet<&str> = HashSet::with_capacity(crates.len() * 2 + 1);
        let mut crate_roots: Vec<String> = Vec::with_capacity(crates.len() + 1);
        crate_roots.push("src/".to_string());
        for crate_dir in &crates {
            patterns.push(format!("/{crate_dir}/Cargo.toml"));
            patterns.push(format!("/{crate_dir}/Cargo.lock"));
            patterns.push(format!("/{crate_dir}/build.rs"));
            patterns.push(format!("/{crate_dir}/src/"));
            crates_set.insert(crate_dir.as_str());
            crate_roots.push(format!("{crate_dir}/src/"));
        }

        let (mut tracked, rs_files) = LazyTrackedIndex::build_and_collect_rs(&ls_buf, &crate_roots);

        let mut inputs: BTreeSet<String> = BTreeSet::new();
        let mut seen: HashSet<(String, String)> = HashSet::with_capacity(rs_files.len() * 2 + 16);
        let mut queue: VecDeque<(String, String)> = VecDeque::with_capacity(rs_files.len() + 16);
        for file in rs_files {
            let owner = owner_crate(file, &crates_set);
            queue.push_back((file.to_string(), owner.to_string()));
        }

        let mut batch: Vec<(String, String)> = Vec::with_capacity(BATCH_CHUNK);
        while !queue.is_empty() {
            batch.clear();
            while batch.len() < BATCH_CHUNK {
                let Some((file, crate_dir)) = queue.pop_front() else {
                    break;
                };
                if seen.insert((file.clone(), crate_dir.clone())) {
                    batch.push((file, crate_dir));
                }
            }
            if batch.is_empty() {
                break;
            }
            for (file, _) in &batch {
                reader.queue_path(file)?;
            }
            reader.flush_requests()?;

            for (file, crate_dir) in &batch {
                let Some(raw) = reader.read_next_blob()? else {
                    continue;
                };
                let text_cow = String::from_utf8_lossy(raw);
                let text: &str = &text_cow;
                let has_path = text.contains("path");
                let has_include = text.contains("include");
                if !has_path && !has_include {
                    continue;
                }
                let pdir = parent_dir(file);
                if has_path {
                    for rel in find_path_sources(text) {
                        let source = norm(&format!("{pdir}/{rel}"))?;
                        if tracked.contains(source.as_bytes()) {
                            if source.ends_with(".rs") {
                                queue.push_back((source.clone(), crate_dir.clone()));
                            }
                            inputs.insert(source);
                        }
                    }
                }
                if has_include {
                    for rel in find_include_sources(text) {
                        let source = norm(&format!("{pdir}/{rel}"))?;
                        if tracked.contains(source.as_bytes()) {
                            if source.ends_with(".rs") {
                                queue.push_back((source.clone(), crate_dir.clone()));
                            }
                            inputs.insert(source);
                        }
                    }
                    if text.contains("include_") {
                        for rel in find_embeds(text) {
                            inputs.insert(norm(&format!("{pdir}/{rel}"))?);
                        }
                        if text.contains("CARGO_MANIFEST_DIR") {
                            for rel in find_embed_roots(text) {
                                let stripped = rel.trim_start_matches('/');
                                let joined = if crate_dir.is_empty() {
                                    stripped.to_string()
                                } else {
                                    format!("{crate_dir}/{stripped}")
                                };
                                inputs.insert(norm(&joined)?);
                            }
                        }
                    }
                }
            }
        }

        for p in inputs {
            if !p.starts_with("src/") && tracked.contains(p.as_bytes()) {
                patterns.push(format!("/{p}"));
            }
        }
        Ok(patterns)
    }

    pub fn run_cli(args: &[String]) -> i32 {
        let Some(repo) = args.first() else {
            eprintln!("Usage: crypto_inputs DEPS_CRYPTO_DIR");
            return 1;
        };
        match collect_patterns(repo) {
            Ok(patterns) => {
                let stdout = io::stdout();
                let mut out = BufWriter::new(stdout.lock());
                let _ = writeln!(out, "{}", patterns.join("\n"));
                let _ = out.flush();
                0
            }
            Err(msg) => {
                eprintln!("{msg}");
                1
            }
        }
    }
}

pub mod goal_brief {
    use super::*;

    /// Match `DATED = re.compile(r"^(\d{4}-\d{2}-\d{2})(?:-[\w.-]+)?\.md$")`.
    pub fn parse_dated_filename(name: &str) -> Option<&str> {
        let stem = name.strip_suffix(".md")?;
        let b = stem.as_bytes();
        if b.len() < 10 {
            return None;
        }
        let valid_date = b[0].is_ascii_digit()
            && b[1].is_ascii_digit()
            && b[2].is_ascii_digit()
            && b[3].is_ascii_digit()
            && b[4] == b'-'
            && b[5].is_ascii_digit()
            && b[6].is_ascii_digit()
            && b[7] == b'-'
            && b[8].is_ascii_digit()
            && b[9].is_ascii_digit();
        if !valid_date {
            return None;
        }
        if b.len() == 10 {
            return Some(&stem[..10]);
        }
        if b[10] != b'-' || b.len() < 12 {
            return None;
        }
        if stem[11..]
            .chars()
            .all(|c| c.is_alphanumeric() || c == '_' || c == '.' || c == '-')
        {
            Some(&stem[..10])
        } else {
            None
        }
    }

    /// Match `HEADING = re.compile(r"^(#{1,6})\s+(.*\S)\s*$")`.
    pub fn parse_heading(line: &str) -> Option<(usize, &str)> {
        let bytes = line.as_bytes();
        let mut hashes = 0;
        while hashes < bytes.len() && bytes[hashes] == b'#' {
            hashes += 1;
        }
        if !(1..=6).contains(&hashes) {
            return None;
        }
        let rest = &line[hashes..];
        let first = rest.chars().next()?;
        if !first.is_whitespace() {
            return None;
        }
        let title = rest.trim();
        if title.is_empty() {
            return None;
        }
        Some((hashes, title))
    }

    #[inline]
    fn contains_open_threads(title: &str) -> bool {
        const NEEDLE: &[u8] = b"open threads";
        let hay = title.as_bytes();
        if hay.len() < NEEDLE.len() {
            return false;
        }
        hay.windows(NEEDLE.len())
            .any(|w| w.eq_ignore_ascii_case(NEEDLE))
    }

    #[inline]
    fn is_standard_heading(title: &str) -> bool {
        let b = title.as_bytes();
        for prefix in [
            &b"what was done"[..],
            &b"decisions made"[..],
            &b"open threads"[..],
            &b"errors"[..],
        ] {
            if b.len() >= prefix.len() && b[..prefix.len()].eq_ignore_ascii_case(prefix) {
                return true;
            }
        }
        false
    }

    #[inline]
    fn is_none_token(s: &str) -> bool {
        s.eq_ignore_ascii_case("none")
            || s.eq_ignore_ascii_case("none.")
            || s.eq_ignore_ascii_case("n/a")
            || s == "-"
    }

    /// Match `NONE_LINE = re.compile(r"[-*]?\s*(none\.?|n/a|-)", re.I).fullmatch(line.strip())`.
    pub fn is_none_line(line: &str) -> bool {
        let s = line.trim();
        if is_none_token(s) {
            return true;
        }
        if let Some(rest) = s.strip_prefix('-').or_else(|| s.strip_prefix('*')) {
            return is_none_token(rest.trim_start());
        }
        false
    }

    fn split_python_lines(text: &str) -> Vec<&str> {
        let mut out = Vec::new();
        let bytes = text.as_bytes();
        let mut start = 0;
        let mut i = 0;
        while i < bytes.len() {
            match bytes[i] {
                b'\n' => {
                    out.push(&text[start..i]);
                    i += 1;
                    start = i;
                }
                b'\r' => {
                    out.push(&text[start..i]);
                    if bytes.get(i + 1) == Some(&b'\n') {
                        i += 2;
                    } else {
                        i += 1;
                    }
                    start = i;
                }
                _ => i += 1,
            }
        }
        if start < bytes.len() {
            out.push(&text[start..]);
        }
        out
    }

    fn read_lossy(path: &Path) -> io::Result<String> {
        let raw = fs::read(path)?;
        Ok(match String::from_utf8(raw) {
            Ok(s) => s,
            Err(e) => String::from_utf8_lossy(&e.into_bytes()).into_owned(),
        })
    }

    pub fn dated_logs(
        log_dir: &Path,
        latest_dates: Option<usize>,
    ) -> io::Result<BTreeMap<String, Vec<PathBuf>>> {
        let mut by_date: BTreeMap<String, Vec<PathBuf>> = BTreeMap::new();
        if !log_dir.is_dir() {
            return Ok(by_date);
        }
        for entry_res in fs::read_dir(log_dir)? {
            let entry = entry_res?;
            let file_name = entry.file_name();
            let Some(name) = file_name.to_str() else {
                continue;
            };
            let Some(date) = parse_dated_filename(name) else {
                continue;
            };
            let is_file = match entry.file_type() {
                Ok(ft) if ft.is_symlink() => entry.path().is_file(),
                Ok(ft) => ft.is_file(),
                Err(_) => false,
            };
            if is_file {
                by_date
                    .entry(date.to_string())
                    .or_default()
                    .push(entry.path());
            }
        }
        if let Some(keep_n) = latest_dates {
            while by_date.len() > keep_n {
                if let Some(oldest) = by_date.keys().next().cloned() {
                    by_date.remove(&oldest);
                } else {
                    break;
                }
            }
        }
        for files in by_date.values_mut() {
            // Topic logs first (`YYYY-MM-DD-<slug>.md`), shared daily log (`YYYY-MM-DD.md`) last.
            files.sort_by(|a, b| {
                let an = a.file_name().and_then(|s| s.to_str()).unwrap_or("");
                let bn = b.file_name().and_then(|s| s.to_str()).unwrap_or("");
                let a_daily = an.len() == 13;
                let b_daily = bn.len() == 13;
                (a_daily, an).cmp(&(b_daily, bn))
            });
        }
        Ok(by_date)
    }

    pub fn open_threads_from_text(file_name: &str, text: &str) -> Vec<(String, Vec<String>)> {
        let mut out: Vec<(String, Vec<String>)> = Vec::new();
        let mut entry = file_name.to_string();
        let mut capture_level: usize = 0;
        let mut buf: Vec<String> = Vec::new();

        let flush = |entry_cur: &str,
                     buf_cur: &mut Vec<String>,
                     out_cur: &mut Vec<(String, Vec<String>)>| {
            let body: Vec<String> = buf_cur.drain(..).filter(|l| !l.trim().is_empty()).collect();
            if !body.is_empty() && !body.iter().all(|l| is_none_line(l)) {
                out_cur.push((entry_cur.to_string(), body));
            }
        };

        for line in split_python_lines(text) {
            if let Some((level, title)) = parse_heading(line) {
                if capture_level != 0 && level <= capture_level {
                    flush(&entry, &mut buf, &mut out);
                    capture_level = 0;
                }
                if contains_open_threads(title) {
                    capture_level = level;
                    continue;
                }
                if level <= 3 && !is_standard_heading(title) {
                    entry = format!("{file_name} :: {title}");
                }
                continue;
            }
            if capture_level != 0 {
                buf.push(line.trim_end().to_string());
            }
        }
        if capture_level != 0 {
            flush(&entry, &mut buf, &mut out);
        }
        out
    }

    pub fn open_threads(path: &Path) -> io::Result<Vec<(String, Vec<String>)>> {
        let name = path.file_name().and_then(|s| s.to_str()).unwrap_or("");
        let text = read_lossy(path)?;
        Ok(open_threads_from_text(name, &text))
    }

    /// Quote string identically to Python's `json.dumps(..., ensure_ascii=True)`.
    pub fn python_json_quote(s: &str, out: &mut String) {
        out.push('"');
        let mut utf16_buf = [0u16; 2];
        for c in s.chars() {
            match c {
                '"' => out.push_str("\\\""),
                '\\' => out.push_str("\\\\"),
                '\x08' => out.push_str("\\b"),
                '\x0c' => out.push_str("\\f"),
                '\n' => out.push_str("\\n"),
                '\r' => out.push_str("\\r"),
                '\t' => out.push_str("\\t"),
                ' '..='~' => out.push(c),
                _ => {
                    for unit in c.encode_utf16(&mut utf16_buf) {
                        let _ = write!(out, "\\u{unit:04x}");
                    }
                }
            }
        }
        out.push('"');
    }

    pub fn format_hook_json(text: &str) -> String {
        let mut out = String::with_capacity(text.len() + 128);
        out.push_str(
            "{\"hookSpecificOutput\": {\"hookEventName\": \"SessionStart\", \"additionalContext\": ",
        );
        python_json_quote(text, &mut out);
        out.push_str("}}");
        out
    }

    pub fn render_brief(
        root: &Path,
        entries: usize,
        max_lines: usize,
        hook_json: bool,
    ) -> io::Result<String> {
        let mut lines: Vec<String> = vec![
            "# Goal brief (tools/goal_brief.py)".to_string(),
            String::new(),
        ];

        let active = root.join("docs").join("ACTIVE.md");
        if active.is_file() {
            let raw = read_lossy(&active)?;
            let slice = match raw.find("## Current goal") {
                Some(idx) => &raw[idx..],
                None => raw.as_str(),
            };
            lines.push("## Pinned goal and active items (docs/ACTIVE.md)".to_string());
            lines.push(String::new());
            // Match Python `lines += [..., text, ""]` where `text` is a single element!
            lines.push(slice.trim().to_string());
            lines.push(String::new());
        } else {
            lines.push(
                "No docs/ACTIVE.md: no pinned goal; falling back to open threads.".to_string(),
            );
            lines.push(String::new());
        }

        let by_date = dated_logs(&root.join("docs").join("session-logs"), Some(2))?;
        let mut found: Vec<(String, Vec<String>)> = Vec::new();
        for files in by_date.values() {
            for f in files {
                found.extend(open_threads(f)?);
            }
        }
        let recent_slice = if found.len() > entries {
            if entries == 0 {
                &found[..]
            } else {
                &found[found.len() - entries..]
            }
        } else {
            &found[..]
        };

        if !recent_slice.is_empty() {
            let dates: Vec<&str> = by_date.keys().rev().take(2).map(String::as_str).collect();
            lines.push(format!(
                "## Open threads from the newest session logs ({})",
                dates.join(", ")
            ));
            lines.push(String::new());
            for (title, body) in recent_slice.iter().rev() {
                lines.push(format!("### {title}"));
                lines.extend(body.iter().cloned());
                lines.push(String::new());
            }
        } else {
            lines.push("No open threads found in docs/session-logs/.".to_string());
            lines.push(String::new());
        }

        lines.extend([
            "## Protocol".to_string(),
            "Work the first unchecked item in docs/ACTIVE.md; if there is none, pick the"
                .to_string(),
            "open thread above that is most recent and not owned by another live session"
                .to_string(),
            "(check the open draft PRs). State the choice in one line. First step,".to_string(),
            "before any other work: add or mark the task's line in docs/ACTIVE.md,".to_string(),
            "commit it alone, push, and open a draft PR named after the task".to_string(),
            "(AGENTS.md, \"First step of every task\"). Mark the PR ready when done.".to_string(),
        ]);

        if lines.len() > max_lines {
            let keep = max_lines.saturating_sub(1);
            lines.truncate(keep);
            lines.push(format!(
                "... (truncated at {max_lines} lines; rerun with --max-lines)"
            ));
        }

        let text = lines.join("\n");
        if hook_json {
            Ok(format_hook_json(&text))
        } else {
            Ok(text)
        }
    }

    fn resolve_repo_root(explicit: Option<PathBuf>) -> PathBuf {
        if let Some(dir) = std::env::var_os("CLAUDE_PROJECT_DIR") {
            if !dir.is_empty() {
                return PathBuf::from(dir);
            }
        }
        if let Some(p) = explicit {
            return p;
        }
        if let Some(dir) = std::env::var_os("ECBENCH_REPO_ROOT") {
            if !dir.is_empty() {
                return PathBuf::from(dir);
            }
        }
        if let Ok(mut cur) = std::env::current_dir() {
            loop {
                if cur.join("tools").join("goal_brief.py").exists() || cur.join(".git").exists() {
                    return cur;
                }
                if !cur.pop() {
                    break;
                }
            }
        }
        PathBuf::from(".")
    }

    pub fn run_cli(args: &[String]) -> i32 {
        let mut entries: usize = 6;
        let mut max_lines: usize = 120;
        let mut hook_json = false;
        let mut explicit_root: Option<PathBuf> = None;

        let mut i = 0;
        while i < args.len() {
            let arg = args[i].as_str();
            match arg {
                "-h" | "--help" => {
                    println!(
                        "usage: goal_brief.py [-h] [--entries ENTRIES] [--max-lines MAX_LINES] [--hook-json]\n\nPrint what the next session should work on."
                    );
                    return 0;
                }
                "--hook-json" => {
                    hook_json = true;
                    i += 1;
                }
                "--entries" => {
                    let Some(v) = args.get(i + 1) else {
                        eprintln!(
                            "goal_brief.py: error: argument --entries: expected one argument"
                        );
                        return 2;
                    };
                    let Ok(parsed) = v.parse::<isize>() else {
                        eprintln!(
                            "goal_brief.py: error: argument --entries: invalid int value: '{v}'"
                        );
                        return 2;
                    };
                    entries = parsed.max(0) as usize;
                    i += 2;
                }
                "--max-lines" => {
                    let Some(v) = args.get(i + 1) else {
                        eprintln!(
                            "goal_brief.py: error: argument --max-lines: expected one argument"
                        );
                        return 2;
                    };
                    let Ok(parsed) = v.parse::<isize>() else {
                        eprintln!(
                            "goal_brief.py: error: argument --max-lines: invalid int value: '{v}'"
                        );
                        return 2;
                    };
                    max_lines = parsed.max(0) as usize;
                    i += 2;
                }
                "--repo-root" => {
                    let Some(v) = args.get(i + 1) else {
                        eprintln!(
                            "goal_brief.py: error: argument --repo-root: expected one argument"
                        );
                        return 2;
                    };
                    explicit_root = Some(PathBuf::from(v));
                    i += 2;
                }
                _ if arg.starts_with("--entries=") => {
                    let v = &arg["--entries=".len()..];
                    let Ok(parsed) = v.parse::<isize>() else {
                        eprintln!(
                            "goal_brief.py: error: argument --entries: invalid int value: '{v}'"
                        );
                        return 2;
                    };
                    entries = parsed.max(0) as usize;
                    i += 1;
                }
                _ if arg.starts_with("--max-lines=") => {
                    let v = &arg["--max-lines=".len()..];
                    let Ok(parsed) = v.parse::<isize>() else {
                        eprintln!(
                            "goal_brief.py: error: argument --max-lines: invalid int value: '{v}'"
                        );
                        return 2;
                    };
                    max_lines = parsed.max(0) as usize;
                    i += 1;
                }
                _ if arg.starts_with("--repo-root=") => {
                    let v = &arg["--repo-root=".len()..];
                    explicit_root = Some(PathBuf::from(v));
                    i += 1;
                }
                _ => {
                    eprintln!("goal_brief.py: error: unrecognized arguments: {arg}");
                    return 2;
                }
            }
        }

        let root = resolve_repo_root(explicit_root);
        match render_brief(&root, entries, max_lines, hook_json) {
            Ok(out) => {
                println!("{out}");
                0
            }
            Err(exc) => {
                // Never block a session start on filesystem errors.
                eprintln!("goal_brief: {exc}");
                0
            }
        }
    }
}

pub fn run_cli<I: IntoIterator<Item = String>>(args: I) -> i32 {
    let argv: Vec<String> = args.into_iter().collect();
    let prog = argv
        .first()
        .and_then(|p| Path::new(p).file_name())
        .and_then(|s| s.to_str())
        .unwrap_or("ecbench_tools_rs");

    if prog.starts_with("crypto_inputs") || prog.starts_with("crypto-inputs") {
        return crypto_inputs::run_cli(&argv[1..]);
    }
    if prog.starts_with("goal_brief") || prog.starts_with("goal-brief") {
        return goal_brief::run_cli(&argv[1..]);
    }

    match argv.get(1).map(String::as_str) {
        Some("crypto-inputs" | "crypto_inputs") => crypto_inputs::run_cli(&argv[2..]),
        Some("goal-brief" | "goal_brief") => goal_brief::run_cli(&argv[2..]),
        Some("-h" | "--help") | None => {
            println!(
                "Usage:\n  ecbench_tools_rs crypto-inputs <repo>\n  ecbench_tools_rs goal-brief [--entries N] [--max-lines M] [--hook-json]"
            );
            if argv.len() <= 1 {
                1
            } else {
                0
            }
        }
        Some(other) => {
            eprintln!("ecbench_tools_rs: unknown subcommand '{other}'");
            1
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::sync::atomic::{AtomicUsize, Ordering};

    static TMP_COUNTER: AtomicUsize = AtomicUsize::new(0);

    struct TempDir(PathBuf);

    impl TempDir {
        fn new(prefix: &str) -> Self {
            let n = TMP_COUNTER.fetch_add(1, Ordering::Relaxed);
            let dir = std::env::temp_dir().join(format!(
                "ecbench_tools_rs_{prefix}_{}_{n}",
                std::process::id()
            ));
            let _ = fs::remove_dir_all(&dir);
            fs::create_dir_all(&dir).expect("create temp dir");
            Self(dir)
        }

        fn path(&self) -> &Path {
            &self.0
        }
    }

    impl Drop for TempDir {
        fn drop(&mut self) {
            let _ = fs::remove_dir_all(&self.0);
        }
    }

    fn init_git_repo(dir: &Path, files: &[(&str, &str)]) {
        for (rel, content) in files {
            let full = dir.join(rel);
            if let Some(p) = full.parent() {
                fs::create_dir_all(p).unwrap();
            }
            fs::write(full, content).unwrap();
        }
        assert!(Command::new("git")
            .args(["init", "-q"])
            .arg(dir)
            .status()
            .unwrap()
            .success());
        assert!(Command::new("git")
            .arg("-C")
            .arg(dir)
            .args(["add", "."])
            .status()
            .unwrap()
            .success());
        assert!(Command::new("git")
            .arg("-C")
            .arg(dir)
            .args([
                "-c",
                "user.name=Test",
                "-c",
                "user.email=test@example.invalid",
                "commit",
                "-qm",
                "fixture",
            ])
            .status()
            .unwrap()
            .success());
    }

    #[test]
    fn norm_normalizes_and_rejects_escape() {
        assert_eq!(
            crypto_inputs::norm("./a/b/../c/./d.rs").unwrap(),
            "a/c/d.rs"
        );
        assert_eq!(crypto_inputs::norm("a//b/.").unwrap(), "a/b");
        let err = crypto_inputs::norm("../outside.rs").unwrap_err();
        assert_eq!(err, "path escapes the crypto checkout: ../outside.rs");
        let err2 = crypto_inputs::norm("a/../../outside.rs").unwrap_err();
        assert_eq!(err2, "path escapes the crypto checkout: a/../../outside.rs");
    }

    #[test]
    fn source_and_manifest_scanners_match_edge_cases() {
        let manifest = r#"
[dependencies]
a = { path = "crates/a", version = "0.1" }
b = { version = "0.2", fpath = "ignored", path = "crates/b" }
c = {
    path = "should_not_cross_newline_before_path"
}
d =
  { features = ["std"], path = "crates/d" }
"#;
        assert_eq!(
            crypto_inputs::find_path_deps(manifest),
            vec!["crates/a", "crates/b", "crates/d"]
        );

        let rs_src = r#"
#[ path = "../research/ext.rs" ]
mod ext;
my_include!("ignored.rs");
include!( "nested.rs" );
const A: &str = include_str!( "../data/a.txt" );
const B: &[u8] = include_bytes!("b.bin");
const C: &str = include_str!(
    concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/fixtures/c.json"
    )
);
"#;
        assert_eq!(
            crypto_inputs::find_path_sources(rs_src),
            vec!["../research/ext.rs"]
        );
        assert_eq!(
            crypto_inputs::find_include_sources(rs_src),
            vec!["nested.rs"]
        );
        assert_eq!(
            crypto_inputs::find_embeds(rs_src),
            vec!["../data/a.txt", "b.bin"]
        );
        assert_eq!(
            crypto_inputs::find_embed_roots(rs_src),
            vec!["/fixtures/c.json"]
        );
    }

    #[test]
    fn collect_patterns_resolves_nested_crates_and_embeds() {
        let tmp = TempDir::new("crypto_inputs");
        init_git_repo(
            tmp.path(),
            &[
                (
                    "Cargo.toml",
                    "[package]\nname = \"root\"\nversion = \"0.1.0\"\n[dependencies]\na = { path = \"crates/a\" }\nghost = { path = \"crates/ghost\" }\n",
                ),
                (
                    "src/lib.rs",
                    "#[path = \"../research/ext.rs\"]\nmod ext;\nconst B: &[u8] = include_bytes!(\"../fixtures/blob.bin\");\n",
                ),
                (
                    "research/ext.rs",
                    "include!(\"nested.rs\");\nconst F: &str = include_str!(\"fix.txt\");\n",
                ),
                ("research/nested.rs", "pub const X: u8 = 1;\n"),
                ("research/fix.txt", "ok\n"),
                ("fixtures/blob.bin", "bytes"),
                (
                    "crates/a/Cargo.toml",
                    "[package]\nname = \"a\"\nversion = \"0.1.0\"\n[dependencies]\nb = { path = \"nested/b\" }\n",
                ),
                ("crates/a/src/lib.rs", "pub fn a() {}\n"),
                (
                    "crates/a/nested/b/Cargo.toml",
                    "[package]\nname = \"b\"\nversion = \"0.1.0\"\n",
                ),
                (
                    "crates/a/nested/b/src/lib.rs",
                    "const T: &str = include_str!(concat!(env!(\"CARGO_MANIFEST_DIR\"), \"/assets/table.json\"));\n",
                ),
                ("crates/a/nested/b/assets/table.json", "{}\n"),
            ],
        );

        let patterns = crypto_inputs::collect_patterns(tmp.path().to_str().unwrap()).unwrap();
        for expected in [
            "/crates/a/Cargo.toml",
            "/crates/a/nested/b/Cargo.toml",
            "/crates/a/nested/b/assets/table.json",
            "/fixtures/blob.bin",
            "/research/ext.rs",
            "/research/fix.txt",
            "/research/nested.rs",
        ] {
            assert!(
                patterns.iter().any(|p| p == expected),
                "missing {expected} in {patterns:?}"
            );
        }
    }

    #[test]
    fn goal_brief_open_threads_dated_logs_and_json_escaping() {
        assert!(goal_brief::is_none_line("-"));
        assert!(goal_brief::is_none_line("--"));
        assert!(goal_brief::is_none_line("- -"));
        assert!(goal_brief::is_none_line("* None."));
        assert!(goal_brief::is_none_line("  N/A "));
        assert!(!goal_brief::is_none_line("- Real task"));

        let tmp = TempDir::new("goal_brief");
        let docs = tmp.path().join("docs");
        let logs = docs.join("session-logs");
        fs::create_dir_all(&logs).unwrap();
        fs::write(
            docs.join("ACTIVE.md"),
            "Preamble\n## Current goal\nVerify tests — no false green.\n\n## Active items\n- [ ] Item 1\n",
        )
        .unwrap();
        for d in 1..=5 {
            fs::write(
                logs.join(format!("2026-12-0{d}.md")),
                format!("# Day {d}\n## Session\n### Open threads\n- None.\n"),
            )
            .unwrap();
        }
        fs::write(
            logs.join("2026-12-05-topic.md"),
            "# Topic\n## Work A\n### Open threads\n- Thread alpha\n",
        )
        .unwrap();

        let md = goal_brief::render_brief(tmp.path(), 6, 120, false).unwrap();
        assert!(md.contains("Verify tests — no false green."));
        assert!(
            md.contains("## Open threads from the newest session logs (2026-12-05, 2026-12-04)")
        );
        assert!(md.contains("### 2026-12-05-topic.md :: Work A\n- Thread alpha"));

        let js = goal_brief::render_brief(tmp.path(), 6, 120, true).unwrap();
        // Em-dash U+2014 must be escaped as `\u2014` to match Python `json.dumps`.
        assert!(js.contains("\\u2014"));
        assert!(js.starts_with("{\"hookSpecificOutput\": {\"hookEventName\": \"SessionStart\", \"additionalContext\": \""));
    }
}

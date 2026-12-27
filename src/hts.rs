use std::ffi::{CStr, CString};
use std::os::raw::{c_char, c_int, c_void};
use std::slice;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::thread;

#[repr(C)]
struct OssvBam {
    _private: [u8; 0],
}

#[repr(C)]
struct FaidxT {
    _private: [u8; 0],
}

extern "C" {
    fn ossv_bam_open(path: *const c_char, ref_path: *const c_char, threads: c_int) -> *mut OssvBam;
    fn ossv_bam_close(b: *mut OssvBam);
    fn ossv_bam_fast_seeks(b: *mut OssvBam);
    fn ossv_bam_seek_window(b: *const OssvBam) -> i64;
    fn ossv_bam_n_targets(b: *const OssvBam) -> c_int;
    fn ossv_bam_target_name(b: *const OssvBam, tid: c_int) -> *const c_char;
    fn ossv_bam_target_len(b: *const OssvBam, tid: c_int) -> i64;
    fn ossv_bam_name2tid(b: *const OssvBam, name: *const c_char) -> c_int;
    fn ossv_bam_seek_coords(b: *mut OssvBam, tid: c_int, beg: i64, end: i64) -> c_int;
    fn ossv_bam_next(b: *mut OssvBam) -> c_int;

    fn ossv_rec_pos(b: *const OssvBam) -> i64;
    fn ossv_rec_mtid(b: *const OssvBam) -> i32;
    fn ossv_rec_mpos(b: *const OssvBam) -> i64;
    fn ossv_rec_isize(b: *const OssvBam) -> i64;
    fn ossv_rec_flag(b: *const OssvBam) -> u16;
    fn ossv_rec_mapq(b: *const OssvBam) -> u8;
    fn ossv_rec_qlen(b: *const OssvBam) -> i32;
    fn ossv_rec_n_cigar(b: *const OssvBam) -> u32;
    fn ossv_rec_cigar(b: *const OssvBam) -> *const u32;
    fn ossv_rec_qname(b: *const OssvBam) -> *const c_char;
    fn ossv_rec_qual(b: *const OssvBam) -> *const u8;
    fn ossv_rec_seq(b: *const OssvBam, out: *mut u8);
    fn ossv_rec_aux_str(b: *const OssvBam, tag: *const c_char) -> *const c_char;

    fn ossv_fai_open(path: *const c_char) -> *mut FaidxT;
    fn ossv_fai_close(fai: *mut FaidxT);
    fn ossv_fai_has_seq(fai: *const FaidxT, chrom: *const c_char) -> c_int;
    fn ossv_fai_fetch(
        fai: *const FaidxT,
        chrom: *const c_char,
        beg: i64,
        end: i64,
        out_len: *mut i64,
    ) -> *mut c_char;
    fn ossv_free(p: *mut c_void);
}

pub const BAM_FPAIRED: u16 = 0x1;
pub const BAM_FPROPER_PAIR: u16 = 0x2;
pub const BAM_FUNMAP: u16 = 0x4;
pub const BAM_FMUNMAP: u16 = 0x8;
pub const BAM_FREVERSE: u16 = 0x10;
pub const BAM_FMREVERSE: u16 = 0x20;
pub const BAM_FREAD1: u16 = 0x40;
pub const BAM_FSECONDARY: u16 = 0x100;
pub const BAM_FQCFAIL: u16 = 0x200;
pub const BAM_FDUP: u16 = 0x400;
pub const BAM_FSUPPLEMENTARY: u16 = 0x800;

pub const CIGAR_M: u32 = 0;
pub const CIGAR_I: u32 = 1;
pub const CIGAR_D: u32 = 2;
pub const CIGAR_N: u32 = 3;
pub const CIGAR_S: u32 = 4;
pub const CIGAR_H: u32 = 5;
pub const CIGAR_EQ: u32 = 7;
pub const CIGAR_X: u32 = 8;

pub struct BamReader {
    ptr: *mut OssvBam,
}

impl BamReader {
    pub fn open(path: &str, ref_path: &str, threads: usize) -> Result<Self, String> {
        let c_path = CString::new(path).map_err(|e| e.to_string())?;
        let c_ref = CString::new(ref_path).map_err(|e| e.to_string())?;
        let ptr = unsafe { ossv_bam_open(c_path.as_ptr(), c_ref.as_ptr(), threads as c_int) };
        if ptr.is_null() {
            return Err(format!("Failed to open BAM/CRAM: {}", path));
        }
        Ok(Self { ptr })
    }

    /// Make scattered CRAM seeks cheaper: auxiliary tags are left undecoded and the reference checksum of
    /// each slice unchecked; the scan for evidence verifies it within the regions called.
    pub fn fast_seeks(&mut self) {
        unsafe { ossv_bam_fast_seeks(self.ptr) }
    }

    /// Seeks decode from the last multiple of this position, whatever they return first.
    pub fn seek_window(&self) -> i64 {
        unsafe { ossv_bam_seek_window(self.ptr) }
    }

    pub fn n_targets(&self) -> usize {
        unsafe { ossv_bam_n_targets(self.ptr) as usize }
    }

    pub fn target_name(&self, tid: i32) -> Option<String> {
        let p = unsafe { ossv_bam_target_name(self.ptr, tid) };
        if p.is_null() {
            return None;
        }
        Some(unsafe { CStr::from_ptr(p).to_string_lossy().into_owned() })
    }

    pub fn target_len(&self, tid: i32) -> i64 {
        unsafe { ossv_bam_target_len(self.ptr, tid) }
    }

    pub fn name2tid(&self, name: &str) -> Option<i32> {
        let c = CString::new(name).ok()?;
        let tid = unsafe { ossv_bam_name2tid(self.ptr, c.as_ptr()) };
        if tid < 0 { None } else { Some(tid) }
    }

    pub fn seek_coords(&mut self, tid: i32, beg: i64, end: i64) -> Result<(), String> {
        let r = unsafe { ossv_bam_seek_coords(self.ptr, tid, beg, end) };
        if r < 0 {
            Err(format!("Failed to seek tid={} {}..{}", tid, beg, end))
        } else {
            Ok(())
        }
    }

    /// Position at the reads that have no coordinate, at the end of the file.
    pub fn seek_unplaced(&mut self) -> Result<(), String> {
        const HTS_IDX_NOCOOR: i32 = -2;
        self.seek_coords(HTS_IDX_NOCOOR, 0, 0)
    }

    /// Returns Ok(true) for a record, Ok(false) on clean EOF (-1), Err on I/O or format error (< -1).
    pub fn next_record(&mut self) -> Result<bool, String> {
        let r = unsafe { ossv_bam_next(self.ptr) };
        if r >= 0 {
            Ok(true)
        } else if r == -1 {
            Ok(false)
        } else {
            Err(format!("htslib read error (code {})", r))
        }
    }

    #[inline]
    pub fn pos(&self) -> i64 {
        unsafe { ossv_rec_pos(self.ptr) }
    }
    #[inline]
    pub fn mtid(&self) -> i32 {
        unsafe { ossv_rec_mtid(self.ptr) }
    }
    #[inline]
    pub fn mpos(&self) -> i64 {
        unsafe { ossv_rec_mpos(self.ptr) }
    }
    #[inline]
    pub fn isize(&self) -> i64 {
        unsafe { ossv_rec_isize(self.ptr) }
    }
    #[inline]
    pub fn flag(&self) -> u16 {
        unsafe { ossv_rec_flag(self.ptr) }
    }
    #[inline]
    pub fn mapq(&self) -> u8 {
        unsafe { ossv_rec_mapq(self.ptr) }
    }
    #[inline]
    pub fn qlen(&self) -> usize {
        unsafe { ossv_rec_qlen(self.ptr).max(0) as usize }
    }

    pub fn cigar(&self) -> &[u32] {
        let n = unsafe { ossv_rec_n_cigar(self.ptr) as usize };
        if n == 0 {
            return &[];
        }
        unsafe { slice::from_raw_parts(ossv_rec_cigar(self.ptr), n) }
    }

    /// Fast 64-bit FNV-1a hash of the read's QNAME for fragment-level deduplication.
    pub fn qname_hash(&self) -> u64 {
        let bytes = unsafe { CStr::from_ptr(ossv_rec_qname(self.ptr)).to_bytes() };
        let mut h: u64 = 0xcbf29ce484222325;
        for &b in bytes {
            h ^= b as u64;
            h = h.wrapping_mul(0x100000001b3);
        }
        h
    }

    pub fn qual(&self) -> &[u8] {
        let l = self.qlen();
        if l == 0 {
            return &[];
        }
        unsafe { slice::from_raw_parts(ossv_rec_qual(self.ptr), l) }
    }

    pub fn seq_into(&self, buf: &mut Vec<u8>) {
        let l = self.qlen();
        buf.resize(l, 0);
        if l > 0 {
            unsafe { ossv_rec_seq(self.ptr, buf.as_mut_ptr()) };
        }
    }

    pub fn aux_str(&self, tag: &[u8; 2]) -> Option<&str> {
        let t = [tag[0] as c_char, tag[1] as c_char];
        let p = unsafe { ossv_rec_aux_str(self.ptr, t.as_ptr()) };
        if p.is_null() {
            return None;
        }
        unsafe { CStr::from_ptr(p).to_str().ok() }
    }
}

impl Drop for BamReader {
    fn drop(&mut self) {
        unsafe { ossv_bam_close(self.ptr) };
    }
}

pub struct FastaReader {
    ptr: *mut FaidxT,
}

impl FastaReader {
    pub fn open(path: &str) -> Result<Self, String> {
        let c = CString::new(path).map_err(|e| e.to_string())?;
        let ptr = unsafe { ossv_fai_open(c.as_ptr()) };
        if ptr.is_null() {
            return Err(format!("Failed to open FASTA index: {}", path));
        }
        Ok(Self { ptr })
    }

    pub fn has_seq(&self, chrom: &str) -> bool {
        let Ok(c) = CString::new(chrom) else {
            return false;
        };
        unsafe { ossv_fai_has_seq(self.ptr, c.as_ptr()) != 0 }
    }

    /// Fetch 0-based inclusive `[beg, end]` (clamped by htslib). Returns uppercase ASCII bytes.
    pub fn fetch(&self, chrom: &str, beg: i64, end: i64) -> Option<Vec<u8>> {
        if end < beg || beg < 0 {
            return None;
        }
        let c = CString::new(chrom).ok()?;
        let mut out_len: i64 = 0;
        let p = unsafe { ossv_fai_fetch(self.ptr, c.as_ptr(), beg, end, &mut out_len) };
        if p.is_null() || out_len <= 0 {
            if !p.is_null() {
                unsafe { ossv_free(p as *mut c_void) };
            }
            return None;
        }
        let mut v = unsafe { slice::from_raw_parts(p as *const u8, out_len as usize).to_vec() };
        unsafe { ossv_free(p as *mut c_void) };
        for b in &mut v {
            *b = b.to_ascii_uppercase();
        }
        Some(v)
    }
}

impl Drop for FastaReader {
    fn drop(&mut self) {
        unsafe { ossv_fai_close(self.ptr) };
    }
}

/// Reference bases an alignment covers.
pub fn ref_length(cigar: &[u32]) -> i64 {
    cigar
        .iter()
        .filter(|&&c| matches!(c & 0xF, CIGAR_M | CIGAR_EQ | CIGAR_X | CIGAR_D | CIGAR_N))
        .map(|&c| (c >> 4) as i64)
        .sum()
}

pub fn revcomp(seq: &[u8]) -> Vec<u8> {
    seq.iter()
        .rev()
        .map(|&b| match b {
            b'A' | b'a' => b'T',
            b'T' | b't' => b'A',
            b'C' | b'c' => b'G',
            b'G' | b'g' => b'C',
            _ => b'N',
        })
        .collect()
}

/// Run `work` on items `0..n` from several threads, each with its own readers, set to
/// `BamReader::fast_seeks` if `scattered`.
pub fn parallel(
    n: usize,
    threads: usize,
    bam: &str,
    ref_fa: &str,
    scattered: bool,
    work: impl Fn(usize, &mut BamReader, &FastaReader) -> Result<(), String> + Sync,
) -> Result<(), String> {
    let next = AtomicUsize::new(0);
    thread::scope(|scope| {
        let run = || {
            let mut reader = BamReader::open(bam, ref_fa, 1)?;
            if scattered {
                reader.fast_seeks();
            }
            let fasta = FastaReader::open(ref_fa)?;
            loop {
                let i = next.fetch_add(1, Ordering::Relaxed);
                if i >= n {
                    return Ok(());
                }
                work(i, &mut reader, &fasta)?;
            }
        };
        let handles: Vec<_> = (0..threads.min(n)).map(|_| scope.spawn(run)).collect();
        handles.into_iter().try_for_each(|h| h.join().expect("worker panicked"))
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::fs;

    #[test]
    fn fasta_fetch_missing_contig_returns_none() {
        let dir = std::env::temp_dir().join(format!("ossv_fai_test_{}", std::process::id()));
        fs::create_dir_all(&dir).unwrap();
        let fa = dir.join("test.fa");
        let fai = dir.join("test.fa.fai");
        fs::write(&fa, ">chr1\nACGTACGTAC\n").unwrap();
        fs::write(&fai, "chr1\t10\t6\t10\t11\n").unwrap();
        let reader = FastaReader::open(fa.to_str().unwrap()).unwrap();
        assert!(reader.has_seq("chr1"));
        assert!(!reader.has_seq("chrUn_decoy"));
        assert_eq!(reader.fetch("chr1", 0, 3), Some(b"ACGT".to_vec()));
        assert_eq!(reader.fetch("chrUn_decoy", 0, 3), None);
        let _ = fs::remove_dir_all(&dir);
    }
}

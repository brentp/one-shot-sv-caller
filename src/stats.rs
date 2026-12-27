use crate::hts::{
    BamReader, BAM_FDUP, BAM_FPROPER_PAIR, BAM_FQCFAIL, BAM_FSECONDARY, BAM_FSUPPLEMENTARY,
    BAM_FUNMAP,
};

#[derive(Debug, Clone)]
pub struct SampleProfile {
    pub read_len: i64,
    pub isize_median: f64,
    pub isize_sd: f64,
    pub isize_max: i64,
    pub mean_depth: f64,
    /// Call diploid germline alleles; false when a matched normal is given.
    pub germline: bool,
}

impl Default for SampleProfile {
    fn default() -> Self {
        Self {
            read_len: 150,
            isize_median: 400.0,
            isize_sd: 90.0,
            isize_max: 950,
            mean_depth: 30.0,
            germline: true,
        }
    }
}

impl SampleProfile {
    /// Estimate read length, insert size distribution, and depth by sampling windows
    /// across the provided contigs/regions.
    pub fn estimate(
        bam_path: &str,
        ref_path: &str,
        regions: &[(i32, i64, i64)],
    ) -> Result<Self, String> {
        let mut reader = BamReader::open(bam_path, ref_path, 2)?;
        let mut rlens: Vec<i64> = Vec::with_capacity(50_000);
        let mut isizes: Vec<i64> = Vec::with_capacity(50_000);
        let mut window_depths: Vec<f64> = Vec::new();

        let mut sample_windows: Vec<(i32, i64, i64)> = Vec::new();
        let target_windows = 24usize;
        let total_len: i64 = regions.iter().map(|(_, s, e)| (e - s).max(0)).sum();
        if total_len > 0 {
            let step = (total_len / (target_windows as i64 + 1)).max(20_000);
            let mut acc = 0i64;
            let mut next_mark = step;
            for &(tid, s, e) in regions {
                let len = e - s;
                while next_mark < acc + len && sample_windows.len() < target_windows {
                    let pos = s + (next_mark - acc);
                    let wend = (pos + 20_000).min(e);
                    if wend - pos >= 5_000 {
                        sample_windows.push((tid, pos, wend));
                    }
                    next_mark += step;
                }
                acc += len;
            }
        }
        if sample_windows.is_empty() && !regions.is_empty() {
            let (tid, s, e) = regions[0];
            sample_windows.push((tid, s, (s + 50_000).min(e)));
        }

        let bad_flags = BAM_FUNMAP | BAM_FSECONDARY | BAM_FQCFAIL | BAM_FDUP | BAM_FSUPPLEMENTARY;
        for (tid, ws, we) in sample_windows {
            reader.seek_coords(tid, ws, we)?;
            let mut bases = 0i64;
            let mut n_reads = 0usize;
            while reader.next_record()? {
                let flag = reader.flag();
                if (flag & bad_flags) != 0 {
                    continue;
                }
                let qlen = reader.qlen() as i64;
                if qlen <= 0 {
                    continue;
                }
                bases += qlen;
                n_reads += 1;
                if rlens.len() < 100_000 {
                    rlens.push(qlen);
                }
                if (flag & BAM_FPROPER_PAIR) != 0 && reader.mapq() >= 20 {
                    let isz = reader.isize();
                    if isz > 0 && isz < 5000 && isizes.len() < 100_000 {
                        isizes.push(isz);
                    }
                }
                if n_reads > 50_000 {
                    break;
                }
            }
            let wlen = (we - ws).max(1) as f64;
            let d = bases as f64 / wlen;
            if d >= 2.0 {
                window_depths.push(d);
            }
        }

        if rlens.is_empty() {
            return Ok(Self::default());
        }
        rlens.sort_unstable();
        let read_len = rlens[rlens.len() / 2].max(50);

        let (isize_median, isize_sd, isize_max) = if isizes.len() >= 100 {
            isizes.sort_unstable();
            let med = isizes[isizes.len() / 2] as f64;
            let mut devs: Vec<f64> = isizes.iter().map(|&x| (x as f64 - med).abs()).collect();
            devs.sort_by(|a, b| a.partial_cmp(b).unwrap());
            let mad = devs[devs.len() / 2].max(15.0);
            let sd = (1.4826 * mad).max(25.0);
            let p999 = isizes[(isizes.len() * 999 / 1000).min(isizes.len() - 1)];
            let max_i = ((med + 6.0 * sd).round() as i64).max(p999 + read_len / 2);
            (med, sd, max_i)
        } else {
            (400.0, 90.0, 950)
        };

        let mean_depth = if !window_depths.is_empty() {
            window_depths.sort_by(|a, b| a.partial_cmp(b).unwrap());
            window_depths[window_depths.len() / 2].clamp(5.0, 300.0)
        } else {
            30.0
        };

        Ok(Self {
            read_len,
            isize_median,
            isize_sd,
            isize_max,
            mean_depth,
            germline: true,
        })
    }

    /// Flank that contains the mates of reads at the edge of a repeat.
    pub fn repeat_flank(&self) -> i64 {
        (self.isize_median + 4.0 * self.isize_sd) as i64
    }

    /// Distance up to which reading on is cheaper than a new seek: about half a CRAM slice (10,000 reads
    /// by default).
    pub fn max_seek_gap(&self) -> i64 {
        (5000.0 * self.read_len as f64 / self.mean_depth) as i64
    }

    /// Whether to read on from one place to the next. Whole megabases are left to separate threads.
    pub fn read_on(&self, a: (i32, i64), b: (i32, i64)) -> bool {
        a.0 == b.0 && b.1 - a.1 <= self.max_seek_gap() && a.1 / 1_000_000 == b.1 / 1_000_000
    }

    pub fn min_sr_support(&self) -> usize {
        ((self.mean_depth * 0.10).round() as usize).clamp(3, 10)
    }

    pub fn min_pe_only_support(&self) -> usize {
        ((self.mean_depth * 0.16).round() as usize).clamp(4, 14)
    }

    pub fn min_combined_support(&self) -> usize {
        ((self.mean_depth * 0.12).round() as usize).clamp(3, 10)
    }

    pub fn min_clip_side(&self) -> usize {
        ((self.mean_depth * 0.08).round() as usize).clamp(3, 8)
    }

    pub fn max_local_depth(&self) -> f64 {
        (self.mean_depth * 4.5).max(120.0)
    }
}

#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <htslib/sam.h>
#include <htslib/faidx.h>
#include <htslib/hts.h>
#include <htslib/cram.h>

typedef struct {
    htsFile *fp;
    bam_hdr_t *hdr;
    hts_idx_t *idx;
    hts_itr_t *itr;
    bam1_t *rec;
} OssvBam;

OssvBam *ossv_bam_open(const char *path, const char *ref_path, int threads) {
    OssvBam *b = (OssvBam *)calloc(1, sizeof(OssvBam));
    if (!b) return NULL;
    b->fp = hts_open(path, "r");
    if (!b->fp) { free(b); return NULL; }
    if (ref_path && ref_path[0] != '\0') {
        hts_set_fai_filename(b->fp, ref_path);
    }
    if (threads > 1) {
        hts_set_threads(b->fp, threads);
    }
    if (b->fp->format.format == cram) hts_set_opt(b->fp, CRAM_OPT_DECODE_MD, 0);
    b->hdr = sam_hdr_read(b->fp);
    if (!b->hdr) { hts_close(b->fp); free(b); return NULL; }
    b->idx = sam_index_load(b->fp, path);
    b->rec = bam_init1();
    return b;
}

/* Decode no auxiliary tags and leave the reference checksum to the readers that scan whole ranges
 * (CRAM only; a no-op for BAM). */
void ossv_bam_fast_seeks(OssvBam *b) {
    if (b->fp->format.format != cram) return;
    hts_set_opt(b->fp, CRAM_OPT_REQUIRED_FIELDS,
                SAM_QNAME | SAM_FLAG | SAM_RNAME | SAM_POS | SAM_MAPQ | SAM_CIGAR | SAM_RNEXT | SAM_PNEXT | SAM_SEQ | SAM_QUAL);
    hts_set_opt(b->fp, CRAM_OPT_IGNORE_MD5, 1);
}

/* Seeks land on the first read of a 16 kb window of a BAM index, but on any slice of a CRAM file. */
int64_t ossv_bam_seek_window(const OssvBam *b) {
    return b->fp->format.format == cram ? 1 : 1 << 14;
}

void ossv_bam_close(OssvBam *b) {
    if (!b) return;
    if (b->itr) hts_itr_destroy(b->itr);
    if (b->rec) bam_destroy1(b->rec);
    if (b->idx) hts_idx_destroy(b->idx);
    if (b->hdr) bam_hdr_destroy(b->hdr);
    if (b->fp) hts_close(b->fp);
    free(b);
}

int ossv_bam_n_targets(const OssvBam *b) {
    return b->hdr->n_targets;
}

const char *ossv_bam_target_name(const OssvBam *b, int tid) {
    if (tid < 0 || tid >= b->hdr->n_targets) return NULL;
    return b->hdr->target_name[tid];
}

int64_t ossv_bam_target_len(const OssvBam *b, int tid) {
    if (tid < 0 || tid >= b->hdr->n_targets) return 0;
    return (int64_t)b->hdr->target_len[tid];
}

int ossv_bam_name2tid(const OssvBam *b, const char *name) {
    return bam_name2id(b->hdr, name);
}

int ossv_bam_seek_coords(OssvBam *b, int tid, int64_t beg, int64_t end) {
    if (!b->idx) return -1;
    if (b->itr) { hts_itr_destroy(b->itr); b->itr = NULL; }
    b->itr = sam_itr_queryi(b->idx, tid, beg, end);
    return b->itr ? 0 : -1;
}

int ossv_bam_next(OssvBam *b) {
    if (b->itr) {
        return sam_itr_next(b->fp, b->itr, b->rec);
    }
    return sam_read1(b->fp, b->hdr, b->rec);
}

int64_t ossv_rec_pos(const OssvBam *b) { return b->rec->core.pos; }
int32_t ossv_rec_mtid(const OssvBam *b) { return b->rec->core.mtid; }
int64_t ossv_rec_mpos(const OssvBam *b) { return b->rec->core.mpos; }
int64_t ossv_rec_isize(const OssvBam *b) { return b->rec->core.isize; }
uint16_t ossv_rec_flag(const OssvBam *b) { return b->rec->core.flag; }
uint8_t ossv_rec_mapq(const OssvBam *b) { return b->rec->core.qual; }
int32_t ossv_rec_qlen(const OssvBam *b) { return b->rec->core.l_qseq; }
uint32_t ossv_rec_n_cigar(const OssvBam *b) { return b->rec->core.n_cigar; }
const uint32_t *ossv_rec_cigar(const OssvBam *b) { return bam_get_cigar(b->rec); }
const char *ossv_rec_qname(const OssvBam *b) { return bam_get_qname(b->rec); }
const uint8_t *ossv_rec_qual(const OssvBam *b) { return bam_get_qual(b->rec); }

void ossv_rec_seq(const OssvBam *b, uint8_t *out) {
    int32_t l = b->rec->core.l_qseq;
    const uint8_t *s = bam_get_seq(b->rec);
    for (int32_t i = 0; i < l; i++) {
        out[i] = (uint8_t)seq_nt16_str[bam_seqi(s, i)];
    }
}

const char *ossv_rec_aux_str(const OssvBam *b, const char tag[2]) {
    uint8_t *aux = bam_aux_get(b->rec, tag);
    if (!aux) return NULL;
    return bam_aux2Z(aux);
}

faidx_t *ossv_fai_open(const char *path) {
    return fai_load(path);
}

void ossv_fai_close(faidx_t *fai) {
    if (fai) fai_destroy(fai);
}

int ossv_fai_has_seq(const faidx_t *fai, const char *chrom) {
    return faidx_has_seq(fai, chrom) ? 1 : 0;
}

char *ossv_fai_fetch(const faidx_t *fai, const char *chrom, int64_t beg, int64_t end, int64_t *out_len) {
    /* Guard against missing alt/decoy contigs so htslib does not spam stderr warnings. */
    if (!faidx_has_seq(fai, chrom)) {
        if (out_len) *out_len = 0;
        return NULL;
    }
    hts_pos_t len = 0;
    char *seq = faidx_fetch_seq64(fai, chrom, (hts_pos_t)beg, (hts_pos_t)end, &len);
    if (out_len) *out_len = (int64_t)len;
    return seq;
}

void ossv_free(void *p) {
    free(p);
}

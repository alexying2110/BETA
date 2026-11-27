/*
 * misp_core.c -- in-process, multi-threaded version of BETA's `misp` motif scanner
 * (original: misp.c + motif.c, "all" mode only).
 *
 * The scoring arithmetic is kept *verbatim* so that every hit score is bit-identical to the
 * original program (BETA only uses the per-sequence max score, printed with "%.2f").
 * Changes, none of which alter any score:
 *   - sequences are parsed and base-encoded once instead of once per motif; base2code() no
 *     longer calls srand(time(NULL)) for every sequence (dead code, it was a large cost);
 *   - threshold_fromP(): heap arrays instead of VLAs (thread stacks are small) and the DP only
 *     visits the non-zero support of the distribution (adding c*0.0 to a non-negative double is
 *     an exact no-op, and the final tail sum skips only zeros), which is ~an order of magnitude
 *     faster;
 *   - lookahead_filter(): the look-ahead array has one extra slot set to 0.0. The original read
 *     one element past the end of a malloc'd block (undefined behaviour, see BUGS.md); with 0.0
 *     the bound is the mathematically intended one and matched the bioconda binary's output on
 *     all our gate data;
 *   - motifs are processed in parallel (each motif is independent), memory is freed;
 *   - dead code (best-window search printing, single-motif mode, file output) is removed.
 * Kept quirks: the last motif of the database is never scanned (`pssm->next != NULL` loops);
 * sequences shorter than the motif produce no value; qsort with a comparator that never returns
 * 0 (tie order is the C library's).
 */
#include <assert.h>
#include <limits.h>
#include <math.h>
#include <pthread.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "misp_core.h"

#define BITSHIFT 2
#define LOGODD_MIN -256
#define KINDS 4
#define PWM_MAX_COL 50
#define PVAL_DP_MULTIPLIER 1000.0
#define PSUDO_SMALL 0.0001
#define PWM_BASE_T 0
#define PWM_BASE_C 1
#define PWM_BASE_G 2
#define PWM_BASE_A 3
#define PWM_BASE_N 4

struct order_s { int pos; double good; };

/* ---------------------------------------------------------------- database parsing (verbatim) */

static void pssm_reader(FILE *fp, struct pssm_matrix *pm)
{
	char *read;
	int i, j, k, first;
	int len = 1000;
	char str[1000];
	char *pch = NULL;

	first = 1;
	pm->kinds = 4;
	pm->len = 0;
	pm->score = (double **)malloc(sizeof(double *) * pm->kinds);
	for (i = 0; i < 4; i++)
		pm->score[i] = (double *)malloc(sizeof(double) * PWM_MAX_COL);
	pm->name = NULL;
	pm->next = NULL;

	read = fgets(str, len, fp);
	i = -1;
	j = 0;
	while (read != NULL && i <= pm->kinds) {
		assert(j < PWM_MAX_COL);
		if (j == 0)
			pch = strtok(str, " ");
		else
			pch = strtok(NULL, " ");
		if (pch == NULL) {
			if (i == -1) {
			} else if (i == 0) {
				pm->len = j; j = 0; i++;
			} else if (i == pm->kinds - 1) {
				i = -1; j = 0;
			} else {
				assert(pm->len == j);
				j = 0; i++;
			}
			read = fgets(str, len, fp);
			continue;
		}
		if (i == -1) {
			if (strncmp(pch, "\n", 1) != 0) {
				if (!first) {
					pm->next = malloc(sizeof(struct pssm_matrix));
					pm = pm->next;
					pm->kinds = 4;
					pm->len = 0;
					pm->next = NULL;
					pm->score = (double **)malloc(sizeof(double *) * pm->kinds);
					for (k = 0; k < 4; k++)
						pm->score[k] = (double *)malloc(sizeof(double) * PWM_MAX_COL);
				}
				pm->name = (char *)malloc(strlen(pch) + 1);
				strcpy(pm->name, pch);
				i = 0;
				first = 0;
			}
			read = fgets(str, len, fp);
		} else {
			pm->score[i][j++] = atof(pch);
		}
	}
	pm->next = NULL;
}

int misp_load_db(const char *path, struct pssm_matrix **out, int *n_scanned)
{
	FILE *fp = fopen(path, "r");
	struct pssm_matrix *head, *pm;
	int n = 0;
	if (fp == NULL)
		return -1;
	head = malloc(sizeof(struct pssm_matrix));
	pssm_reader(fp, head);
	fclose(fp);
	for (pm = head; pm->next != NULL; pm = pm->next)
		n++; /* the original never scans the last record */
	*out = head;
	*n_scanned = n;
	return 0;
}

void misp_free_db(struct pssm_matrix *pm)
{
	while (pm != NULL) {
		struct pssm_matrix *next = pm->next;
		int i;
		for (i = 0; i < 4; i++)
			free(pm->score[i]);
		free(pm->score);
		free(pm->name);
		free(pm);
		pm = next;
	}
}

/* ------------------------------------------------------------------ helpers (verbatim maths) */

static void bg_counter(unsigned long *acnt, unsigned long *ccnt, unsigned long *other, const char *seq, int n)
{
	int i;
	for (i = 0; i < n; ++i) {
		switch (seq[i]) {
		case 'A': case 'T': case 'a': case 't': (*acnt)++; break;
		case 'C': case 'G': case 'c': case 'g': (*ccnt)++; break;
		default: (*other)++;
		}
	}
}

float misp_cg_percent(const char *const *seqs, const int *lens, int n_seqs)
{
	unsigned long a = 0, c = 0, other = 0;
	int s;
	for (s = 0; s < n_seqs; s++)
		bg_counter(&a, &c, &other, seqs[s], lens[s]);
	if (a + c < 50)
		return 0.5;
	return ((double)c) / (a + c);
}

/* logodd transform of one motif (original pssm2logodd applied per record) */
static void pssm2logodd_one(const struct pssm_matrix *src, double **dst, double c_p)
{
	int i, j;
	for (i = 0; i < src->kinds; ++i)
		for (j = 0; j < src->len; ++j) {
			if (i == PWM_BASE_G || i == PWM_BASE_C)
				dst[i][j] = log(2 * src->score[i][j] / c_p + PSUDO_SMALL);
			else
				dst[i][j] = log(2 * src->score[i][j] / (1 - c_p) + PSUDO_SMALL);
		}
}

static double threshold_fromP(double **score, int len, double c_p, double p)
{
	int i, j, max, min, maxT, minV, tmp, r, s;
	int lo, hi, nlo, nhi, smin, smax;
	int mat[KINDS][PWM_MAX_COL];
	double *table0, *table1, sum, result;

	assert(len > 0);
	for (i = 0; i < len; ++i)
		for (j = 0; j < KINDS; ++j) {
			if (score[j][i] > 0.0)
				mat[j][i] = (int)(PVAL_DP_MULTIPLIER * score[j][i] + 0.5);
			else
				mat[j][i] = (int)(PVAL_DP_MULTIPLIER * score[j][i] - 0.5);
		}
	maxT = 0;
	minV = INT_MAX;
	for (i = 0; i < len; ++i) {
		max = mat[0][i];
		min = max;
		for (j = 1; j < KINDS; ++j) {
			tmp = mat[j][i];
			if (max < tmp) max = tmp;
			else if (min > tmp) min = tmp; /* sic: `else if` as in the original */
		}
		maxT += max;
		if (minV > min) minV = min;
	}
	tmp = maxT - len * minV;
	table0 = calloc((size_t)tmp + 1, sizeof(double));
	table1 = calloc((size_t)tmp + 1, sizeof(double));
	lo = INT_MAX; hi = -1;
	for (j = 0; j < KINDS; ++j) {
		s = mat[j][0] - minV;
		if (j == PWM_BASE_C || j == PWM_BASE_G)
			table0[s] += c_p;
		else
			table0[s] += 0.5 - c_p;
		if (s < lo) lo = s;
		if (s > hi) hi = s;
	}
	for (i = 1; i < len; ++i) {
		smin = INT_MAX; smax = -1;
		for (j = 0; j < KINDS; ++j) {
			double w = (j == PWM_BASE_C || j == PWM_BASE_G) ? c_p : (0.5 - c_p);
			s = mat[j][i] - minV;
			if (s < smin) smin = s;
			if (s > smax) smax = s;
			/* original: for (r = s; r <= tmp; ++r) table1[r] += w * table0[r-s];
			   only r-s in [lo, hi] can be non-zero */
			nlo = lo + s;
			nhi = hi + s;
			if (nhi > tmp) nhi = tmp;
			for (r = nlo; r <= nhi; ++r)
				table1[r] += w * table0[r - s];
		}
		nlo = lo + smin; nhi = hi + smax;
		if (nhi > tmp) nhi = tmp;
		for (r = lo; r <= hi; ++r) table0[r] = 0.0;
		for (r = nlo; r <= nhi; ++r) {
			table0[r] = table1[r];
			table1[r] = 0.0;
		}
		lo = nlo; hi = nhi;
	}
	sum = 0.0;
	result = (double)(((len) * minV) / PVAL_DP_MULTIPLIER);
	for (r = hi; r >= 0; --r) { /* entries above `hi` are zero: adding them is a no-op */
		sum += table0[r];
		if (sum > p) {
			result = (double)((r + (len) * minV + 1) / PVAL_DP_MULTIPLIER);
			break;
		}
	}
	free(table0);
	free(table1);
	return result;
}

static int compare(const void *a, const void *b)
{
	if (((*(const struct order_s **)a)->good - (*(const struct order_s **)b)->good) > 0)
		return 1;
	else
		return -1;
}

static void expected_difference(double **score, int len, float c_p, double *ediff)
{
	int i, j;
	float max;
	for (i = 0; i < len; ++i) {
		max = LOGODD_MIN;
		for (j = 0; j < KINDS; ++j)
			if (max < score[j][i])
				max = score[j][i];
		ediff[i] = max;
		for (j = 0; j < KINDS; ++j) {
			if (j == PWM_BASE_C || j == PWM_BASE_G)
				ediff[i] -= c_p * score[j][i];
			else
				ediff[i] -= (0.5 - c_p) * score[j][i];
		}
	}
}

/* Scan all sequences with one motif; writes one value per sequence of length >= motif length
   (the "%.2f" text value of the best hit minus threshold, or 0.0). Returns number written. */
static int lookahead_filter(int q, const struct misp_seqs *sq, double **score, int len, float c_p,
                            double tol, double *values)
{
	int i, j, s, nout = 0;
	int window_pos;
	struct order_s **order, *order_mem;
	double *good, *lookahead, *scores;
	int pos_max;
	double hit_max, tmp, tmp_max;
	uint_fast32_t *sA, code;
	const uint_fast32_t size = 1 << (BITSHIFT * q);
	char buf[64];

	if (q > len)
		return lookahead_filter(len, sq, score, len, c_p, tol, values);
	sA = calloc(q, sizeof(uint_fast32_t));
	good = malloc(sizeof(double) * len);
	tmp = 0;
	expected_difference(score, len, c_p, good);
	for (i = 0; i < q; ++i)
		tmp += good[i];
	tmp_max = tmp;
	window_pos = 0;
	for (i = 0; i < len - q; ++i) {
		tmp -= good[i];
		tmp += good[i + q];
		if (tmp > tmp_max) {
			tmp_max = tmp;
			window_pos = i + 1;
		}
	}
	order = calloc(len - q + 1, sizeof(struct order_s *));
	order_mem = calloc(len - q + 1, sizeof(struct order_s));
	for (i = 0; i < window_pos; ++i) {
		order[i] = &order_mem[i];
		order[i]->pos = i;
		order[i]->good = good[i];
	}
	for (i = window_pos + q; i < len; ++i) {
		order[i - q] = &order_mem[i - q];
		order[i - q]->pos = i;
		order[i - q]->good = good[i];
	}
	qsort(order, len - q, sizeof(struct order_s *), compare);
	lookahead = malloc(sizeof(double) * (len - q + 1));
	lookahead[len - q] = 0.0; /* original: uninitialised read past the end */
	for (j = len - q; j > 0; --j) {
		tmp_max = LOGODD_MIN;
		for (i = 0; i < KINDS; ++i)
			if (tmp_max < score[i][order[j - 1]->pos])
				tmp_max = score[i][order[j - 1]->pos];
		lookahead[j - 1] = lookahead[j] + tmp_max;
	}
	scores = malloc(sizeof(double) * size);
	tmp = 0;
	for (j = 0; j < q; ++j)
		tmp = tmp + score[0][window_pos + j];
	scores[0] = tmp;
	code = 0;
	while (1) {
		++code;
		if (code >= size)
			break;
		scores[code] = scores[code - 1];
		j = q - 1;
		while (j >= 0) {
			if (sA[j] < KINDS - 1) {
				scores[code] += score[sA[j] + 1][j + window_pos] - score[sA[j]][j + window_pos];
				++sA[j];
				break;
			} else {
				scores[code] += score[0][j + window_pos] - score[KINDS - 1][j + window_pos];
				sA[j] = 0;
				--j;
			}
		}
	}
	tmp = 0;
	tmp_max = tol - lookahead[0];

	for (s = 0; s < sq->n; s++) {
		const short *seq_code = sq->code[s];
		int bufsize = sq->len[s];
		int index_N = 0, i_coming_in = 0, order_coming_in = 0;
		if (bufsize < len)
			continue;
		hit_max = -10000;
		pos_max = -1;
		for (i = 0; i + len <= bufsize; ++i) {
			if (i == 0) {
				code = 0;
				for (j = i + window_pos; j < i + window_pos + q - 1; ++j) {
					if (seq_code[j] == 4) index_N = j;
					code = (code << BITSHIFT) + seq_code[j];
				}
				if (index_N) continue;
			}
			i_coming_in = i + window_pos + q - 1;
			code = ((code << BITSHIFT) + seq_code[i_coming_in]) & (size - 1);
			if (index_N) { index_N--; continue; }
			if (seq_code[i_coming_in] == 4) { index_N = i_coming_in - i; continue; }
			tmp = scores[code];
			if (tmp < tmp_max)
				continue;
			for (j = 0; j < len - q; ++j) {
				order_coming_in = i + order[j]->pos;
				if (tmp + lookahead[j] < tol) break;
				if (seq_code[order_coming_in] == 4) { tmp = tol - 1; break; }
				tmp += score[seq_code[order_coming_in]][order[j]->pos];
			}
			if (tmp > hit_max) { hit_max = tmp; pos_max = i; }
		}
		for (i = bufsize - 1; i + 1 - len >= 0; --i) {
			if (i == bufsize - 1) {
				index_N = 0;
				code = 0;
				for (j = i - window_pos; j > i - window_pos - q + 1; --j) {
					if (seq_code[j] == 4) index_N = -j;
					code = (code << BITSHIFT) + (3 - seq_code[j]);
				}
				if (index_N) continue;
			}
			i_coming_in = i - window_pos - q + 1;
			code = ((code << BITSHIFT) + (3 - seq_code[i_coming_in])) & (size - 1);
			if (index_N) { index_N++; continue; }
			if (seq_code[i_coming_in] == 4) { index_N = i_coming_in - i; continue; }
			tmp = scores[code];
			if (tmp < tmp_max) continue;
			for (j = 0; j < len - q; ++j) {
				order_coming_in = i - order[j]->pos;
				if (tmp + lookahead[j] < tol) break;
				if (seq_code[order_coming_in] == 4) { tmp = tol - 1; break; }
				tmp += score[3 - seq_code[order_coming_in]][order[j]->pos];
			}
			if (tmp > hit_max) { hit_max = tmp; pos_max = -i; }
		}
		(void)pos_max;
		if (hit_max > tol) {
			/* the value BETA reads is the "%.2f" text; round-trip it so Python sees the same double */
			snprintf(buf, sizeof buf, "%.2f", hit_max - tol);
			values[nout++] = strtod(buf, NULL);
		} else {
			values[nout++] = 0.0;
		}
	}
	free(sA); free(good); free(order); free(order_mem); free(lookahead); free(scores);
	return nout;
}

/* ---------------------------------------------------------------------------- sequences */

void misp_encode(const char *seq, int n, short *code)
{
	int i;
	for (i = 0; i < n; ++i) {
		switch (seq[i]) {
		case 'A': case 'a': code[i] = PWM_BASE_A; break;
		case 'C': case 'c': code[i] = PWM_BASE_C; break;
		case 'T': case 't': code[i] = PWM_BASE_T; break;
		case 'G': case 'g': code[i] = PWM_BASE_G; break;
		default: code[i] = PWM_BASE_N; break;
		}
	}
	code[n] = -1;
}

/* ------------------------------------------------------------------------------ driver */

struct job {
	struct pssm_matrix **motifs;
	int n_motifs;
	const struct misp_seqs *sq;
	float p_cg;
	double p_value;
	double *values;   /* n_motifs x n_seqs */
	int *counts;
	int next;
	pthread_mutex_t lock;
};

static void scan_one(struct job *jb, int m)
{
	struct pssm_matrix *pm = jb->motifs[m];
	double *rows[KINDS];
	double mem[KINDS * PWM_MAX_COL];
	int k;
	for (k = 0; k < KINDS; k++)
		rows[k] = mem + k * PWM_MAX_COL;
	pssm2logodd_one(pm, rows, jb->p_cg);
	jb->counts[m] = lookahead_filter(5, jb->sq, rows, pm->len, jb->p_cg / 2.0,
	                                 threshold_fromP(rows, pm->len, jb->p_cg / 2.0, jb->p_value),
	                                 jb->values + (size_t)m * jb->sq->n);
}

static void *worker(void *arg)
{
	struct job *jb = arg;
	for (;;) {
		int m;
		pthread_mutex_lock(&jb->lock);
		m = jb->next++;
		pthread_mutex_unlock(&jb->lock);
		if (m >= jb->n_motifs)
			return NULL;
		scan_one(jb, m);
	}
}

int misp_scan_all(struct pssm_matrix *db, int n_motifs, const struct misp_seqs *sq, float p_cg,
                  double p_value, int threads, double *values, int *counts)
{
	struct job jb;
	struct pssm_matrix *pm;
	pthread_t tid[64];
	int i, m = 0;

	jb.motifs = malloc(sizeof(struct pssm_matrix *) * (n_motifs + 1));
	for (pm = db; pm->next != NULL && m < n_motifs; pm = pm->next)
		jb.motifs[m++] = pm;
	jb.n_motifs = m;
	jb.sq = sq;
	jb.p_cg = p_cg;
	jb.p_value = p_value;
	jb.values = values;
	jb.counts = counts;
	jb.next = 0;
	pthread_mutex_init(&jb.lock, NULL);
	if (threads < 1) threads = 1;
	if (threads > 64) threads = 64;
	if (threads == 1) {
		worker(&jb);
	} else {
		for (i = 0; i < threads; i++)
			pthread_create(&tid[i], NULL, worker, &jb);
		for (i = 0; i < threads; i++)
			pthread_join(tid[i], NULL);
	}
	pthread_mutex_destroy(&jb.lock);
	free(jb.motifs);
	return m;
}

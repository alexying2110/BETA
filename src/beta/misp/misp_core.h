#ifndef MISP_CORE_H
#define MISP_CORE_H

struct pssm_matrix {
	double **score;   /* score[kind][position] */
	int len;
	short kinds;
	char *name;       /* as read from the DB, including the trailing newline */
	struct pssm_matrix *next;
};

struct misp_seqs {
	int n;
	const int *len;
	const short *const *code;
};

int misp_load_db(const char *path, struct pssm_matrix **out, int *n_scanned);
void misp_free_db(struct pssm_matrix *pm);
float misp_cg_percent(const char *const *seqs, const int *lens, int n_seqs);
void misp_encode(const char *seq, int n, short *code);
int misp_scan_all(struct pssm_matrix *db, int n_motifs, const struct misp_seqs *sq, float p_cg,
                  double p_value, int threads, double *values, int *counts);
#endif

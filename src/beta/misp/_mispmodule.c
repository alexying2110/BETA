/* Python binding: beta._misp.scan(db_path, sequences, p_value, threads)
 *   -> (names: list[str], counts: bytes(int32[n_motifs]), values: bytes(float64[n_motifs*n_seqs]), p_cg)
 * values[m*n_seqs + k] is the k-th value for motif m (only counts[m] are valid; sequences
 * shorter than the motif are skipped, as in misp). */
#define PY_SSIZE_T_CLEAN
#include <Python.h>
#include <stdlib.h>
#include <string.h>
#include "misp_core.h"

static PyObject *scan(PyObject *self, PyObject *args)
{
	const char *db_path;
	PyObject *seqs_obj, *names = NULL, *res = NULL;
	double p_value;
	int threads, n_motifs, i, n;
	struct pssm_matrix *db, *pm;
	const char **raw = NULL;
	int *lens = NULL, *counts = NULL;
	short **codes = NULL;
	double *values = NULL;
	float p_cg;
	struct misp_seqs sq;

	if (!PyArg_ParseTuple(args, "sOdi", &db_path, &seqs_obj, &p_value, &threads))
		return NULL;
	seqs_obj = PySequence_Fast(seqs_obj, "sequences must be a sequence of bytes");
	if (!seqs_obj)
		return NULL;
	n = (int)PySequence_Fast_GET_SIZE(seqs_obj);
	if (misp_load_db(db_path, &db, &n_motifs) != 0) {
		Py_DECREF(seqs_obj);
		return PyErr_SetFromErrnoWithFilename(PyExc_OSError, db_path);
	}
	raw = calloc(n + 1, sizeof(char *));
	lens = calloc(n + 1, sizeof(int));
	codes = calloc(n + 1, sizeof(short *));
	for (i = 0; i < n; i++) {
		PyObject *b = PySequence_Fast_GET_ITEM(seqs_obj, i);
		char *buf; Py_ssize_t len;
		if (PyBytes_AsStringAndSize(b, &buf, &len) < 0)
			goto done;
		raw[i] = buf;
		lens[i] = (int)len;
		codes[i] = malloc(sizeof(short) * (len + 1));
		misp_encode(buf, (int)len, codes[i]);
	}
	values = malloc(sizeof(double) * ((size_t)n_motifs * (n ? n : 1)));
	counts = calloc(n_motifs + 1, sizeof(int));
	sq.n = n; sq.len = lens; sq.code = (const short *const *)codes;
	Py_BEGIN_ALLOW_THREADS
	p_cg = misp_cg_percent(raw, lens, n);
	misp_scan_all(db, n_motifs, &sq, p_cg, p_value, threads, values, counts);
	Py_END_ALLOW_THREADS
	names = PyList_New(0);
	for (i = 0, pm = db; i < n_motifs; i++, pm = pm->next) {
		PyObject *s = PyUnicode_FromString(pm->name);
		PyList_Append(names, s);
		Py_DECREF(s);
	}
	res = Py_BuildValue("(Oy#y#d)", names,
	                    (const char *)counts, (Py_ssize_t)(sizeof(int) * n_motifs),
	                    (const char *)values, (Py_ssize_t)(sizeof(double) * (size_t)n_motifs * n),
	                    (double)p_cg);
done:
	Py_XDECREF(names);
	for (i = 0; i < n; i++)
		free(codes[i]);
	free(codes); free(lens); free(raw); free(values); free(counts);
	misp_free_db(db);
	Py_DECREF(seqs_obj);
	return res;
}

static PyMethodDef methods[] = {
	{"scan", scan, METH_VARARGS, "Scan sequences with every motif of a misp DB (see module doc)."},
	{NULL, NULL, 0, NULL}
};

static struct PyModuleDef moddef = {
	PyModuleDef_HEAD_INIT, "_misp",
	"BETA's misp motif scanner (in-process, multi-threaded, output-identical).", -1, methods
};

PyMODINIT_FUNC PyInit__misp(void) { return PyModule_Create(&moddef); }
